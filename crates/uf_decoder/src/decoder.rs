//! Weighted Union-Find decoding: cluster growth followed by peeling.
//!
//! The graph has nodes `0..num_detectors` for the detectors plus one boundary node with index
//! `num_detectors`. Decoding a syndrome (the list of fired detectors, or *defects*) has two
//! stages, following Delfosse & Nickerson (2021):
//!
//! 1. **Growth.** Every defect starts as its own cluster. A cluster is *active* while it holds an
//!    odd number of defects and does not contain the boundary. Each round, every active cluster
//!    grows along all edges leaving it by the same amount: the smallest amount that makes some
//!    edge fully grown. An edge between two active clusters grows from both ends, so twice as
//!    fast. Fully grown edges fuse the clusters at their ends. This repeats until no cluster is
//!    active.
//! 2. **Peeling.** In each cluster, a spanning tree of the fully grown edges is peeled from the
//!    leaves inwards. A leaf that holds a defect puts its tree edge in the correction and passes
//!    the defect to its parent. Trees that contain the boundary are rooted there, so the boundary
//!    can absorb a leftover defect. The decoder returns the XOR of the correction edges'
//!    observable masks.
//!
//! Growth is event-driven. Each edge stores its growth at some time, the time, and its *rate*:
//! how many of its ends are in active clusters (0, 1 or 2). Its growth at any later time follows
//! from those, and its completion time (when the growth reaches the weight) sits in an indexed
//! min-heap. A round jumps to the earliest completion time and fuses every edge completing then,
//! exactly as the round-by-round description above. Rates are then updated only where they can
//! have changed: at the nodes of the smaller side of each merge, and across the whole frontier of
//! a cluster whose active or inactive status flipped. Clusters that did not change are not
//! rescanned.
//!
//! All working memory lives in the [`Decoder`], sized in [`Decoder::new`] for the largest
//! syndrome, and is reset after each call by touching only the entries that call changed. So
//! `decode` never allocates.

/// One edge of the matching graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Edge {
    /// One endpoint: a detector index, or `num_detectors` for the boundary.
    pub u: usize,
    /// The other endpoint, distinct from `u`.
    pub v: usize,
    /// The edge weight, at least 1. See [`crate::weight_from_probability`].
    pub weight: u32,
    /// Bit `i` is set if this error flips logical observable `i`.
    pub obs_mask: u64,
}

/// Marks a node with no tree edge (a tree root, or a node not yet reached).
const NO_EDGE: usize = usize::MAX;
/// Marks the end of a frontier list, or an empty one.
const NO_NODE: usize = usize::MAX;
/// Marks an edge that is not in the heap.
const NOT_QUEUED: usize = usize::MAX;

/// A weighted Union-Find decoder over a fixed matching graph.
///
/// Cloning gives an independent decoder for the same graph, e.g. one per thread.
#[derive(Clone)]
pub struct Decoder {
    num_detectors: usize,
    edges: Vec<Edge>,
    /// Compressed adjacency: the edges at node `x` are `adj[adj_start[x]..adj_start[x + 1]]`.
    adj_start: Vec<usize>,
    adj: Vec<usize>,

    // Union-Find forest over nodes. `size`, `odd`, `has_boundary`, `frontier_head` and
    // `frontier_tail` are only meaningful at roots.
    parent: Vec<usize>,
    size: Vec<usize>,
    /// The cluster holds an odd number of defects.
    odd: Vec<bool>,
    /// The cluster contains the boundary node.
    has_boundary: Vec<bool>,
    /// Each cluster's *frontier*, the nodes that may still have edges leaving it, as a linked
    /// list threaded through `frontier_next`. Merging two frontiers is O(1) and needs no
    /// allocation.
    frontier_head: Vec<usize>,
    frontier_tail: Vec<usize>,
    frontier_next: Vec<usize>,

    // Edge growth. An edge's growth at time `t >= grown_at[e]` is
    // `min(weight, growth[e] + rate[e] * (t - grown_at[e]))`.
    growth: Vec<u32>,
    grown_at: Vec<u64>,
    /// How many of the edge's ends are in active clusters; 0 for edges inside one cluster.
    rate: Vec<u8>,
    /// Min-heap of (completion time, edge) for edges with a nonzero rate.
    heap: Vec<(u64, usize)>,
    /// Each edge's index in `heap`, or `NOT_QUEUED`.
    heap_pos: Vec<usize>,
    /// The current time of the growth stage.
    now: u64,

    // Per-call scratch, reset by `reset`.
    /// The defects still unmatched during peeling.
    syndrome: Vec<bool>,
    touched: Vec<bool>,
    touched_nodes: Vec<usize>,
    edge_touched: Vec<bool>,
    touched_edges: Vec<usize>,
    /// Edges that became fully grown this round.
    fused: Vec<usize>,
    /// The roots, at the start of this round, of every cluster that merges in it.
    round_roots: Vec<usize>,
    /// Whether each of `round_roots` was active at the start of the round.
    start_active: Vec<bool>,
    queued: Vec<bool>,
    /// Nodes whose edges need new rates this round (the smaller side of each merge).
    rescan: Vec<usize>,
    rescan_marked: Vec<bool>,
    /// Peeling: the tree edge from each node to its parent.
    tree_edge: Vec<usize>,
    visited: Vec<bool>,
    /// Peeling: nodes in breadth-first order, so leaves come last.
    order: Vec<usize>,
}

/// Find the root of `x`'s cluster, halving the path on the way up.
fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

impl Edge {
    /// The endpoint of this edge that is not `x`.
    fn other(&self, x: usize) -> usize {
        if self.u == x { self.v } else { self.u }
    }
}

impl Decoder {
    /// Build a decoder for a graph with detectors `0..num_detectors` and a boundary node
    /// `num_detectors`.
    ///
    /// # Panics
    ///
    /// If an edge has an endpoint above `num_detectors`, joins a node to itself, or has
    /// weight 0.
    pub fn new(num_detectors: usize, edges: Vec<Edge>) -> Self {
        let num_nodes = num_detectors + 1;
        let mut degree = vec![0usize; num_nodes];
        for (i, edge) in edges.iter().enumerate() {
            assert!(
                edge.u < num_nodes && edge.v < num_nodes,
                "edge {i} ({}, {}) has an endpoint above the boundary node {num_detectors}",
                edge.u,
                edge.v
            );
            assert!(edge.u != edge.v, "edge {i} joins node {} to itself", edge.u);
            assert!(edge.weight >= 1, "edge {i} has weight 0");
            degree[edge.u] += 1;
            degree[edge.v] += 1;
        }

        let mut adj_start = Vec::with_capacity(num_nodes + 1);
        adj_start.push(0);
        for d in &degree {
            adj_start.push(adj_start.last().unwrap() + d);
        }
        let mut fill = adj_start[..num_nodes].to_vec();
        let mut adj = vec![0; adj_start[num_nodes]];
        for (i, edge) in edges.iter().enumerate() {
            for x in [edge.u, edge.v] {
                adj[fill[x]] = i;
                fill[x] += 1;
            }
        }

        let num_edges = edges.len();
        let mut has_boundary = vec![false; num_nodes];
        has_boundary[num_detectors] = true;
        // Every work list is sized here for its largest possible length, so `decode` never
        // needs to grow one: each node is touched, recorded as a round root, queued for a
        // rescan or put in BFS order at most once; each edge is touched, in the heap, or fused
        // at most once.
        Self {
            num_detectors,
            edges,
            adj_start,
            adj,
            parent: (0..num_nodes).collect(),
            size: vec![1; num_nodes],
            odd: vec![false; num_nodes],
            has_boundary,
            frontier_head: vec![NO_NODE; num_nodes],
            frontier_tail: vec![NO_NODE; num_nodes],
            frontier_next: vec![NO_NODE; num_nodes],
            growth: vec![0; num_edges],
            grown_at: vec![0; num_edges],
            rate: vec![0; num_edges],
            heap: Vec::with_capacity(num_edges),
            heap_pos: vec![NOT_QUEUED; num_edges],
            now: 0,
            syndrome: vec![false; num_nodes],
            touched: vec![false; num_nodes],
            touched_nodes: Vec::with_capacity(num_nodes),
            edge_touched: vec![false; num_edges],
            touched_edges: Vec::with_capacity(num_edges),
            fused: Vec::with_capacity(num_edges),
            round_roots: Vec::with_capacity(num_nodes),
            start_active: vec![false; num_nodes],
            queued: vec![false; num_nodes],
            rescan: Vec::with_capacity(num_nodes),
            rescan_marked: vec![false; num_nodes],
            tree_edge: vec![NO_EDGE; num_nodes],
            visited: vec![false; num_nodes],
            order: Vec::with_capacity(num_nodes),
        }
    }

    /// The number of detectors, which is also the index of the boundary node.
    pub fn num_detectors(&self) -> usize {
        self.num_detectors
    }

    /// Decode one syndrome, given as the indices of the fired detectors, and return the
    /// predicted observable flips as a bit mask.
    ///
    /// A detector listed twice cancels out. If some defects cannot be paired at all (for
    /// example, a defect on a detector with no edges), they are left uncorrected.
    ///
    /// # Panics
    ///
    /// If a defect index is not below `num_detectors`.
    pub fn decode(&mut self, defects: &[usize]) -> u64 {
        for &d in defects {
            assert!(
                d < self.num_detectors,
                "defect {d} is out of range for {} detectors",
                self.num_detectors
            );
            self.touch(d);
            self.syndrome[d] ^= true;
            self.odd[d] ^= true;
        }
        for i in 0..self.touched_nodes.len() {
            let x = self.touched_nodes[i];
            self.update_rates_at(x);
        }
        self.grow();
        let correction = self.peel();
        self.reset();
        correction
    }

    /// A cluster is active while it has odd parity and does not touch the boundary.
    fn is_active(&self, root: usize) -> bool {
        self.odd[root] && !self.has_boundary[root]
    }

    /// Record that this call changed node `x`, and give a new node a frontier of itself.
    fn touch(&mut self, x: usize) {
        if !self.touched[x] {
            self.touched[x] = true;
            self.touched_nodes.push(x);
            // The boundary never grows, so it is never put on a frontier.
            if x != self.num_detectors {
                self.frontier_head[x] = x;
                self.frontier_tail[x] = x;
            }
        }
    }

    /// Stage 1: fuse edges in order of completion time until no cluster is active.
    fn grow(&mut self) {
        while let Some(&(time, _)) = self.heap.first() {
            self.now = time;
            while let Some(&(t, e)) = self.heap.first() {
                if t != time {
                    break;
                }
                self.heap_remove(e);
                self.growth[e] = self.edges[e].weight;
                self.grown_at[e] = time;
                self.rate[e] = 0;
                self.fused.push(e);
            }
            self.fuse();
        }
    }

    /// Merge the clusters at the ends of this round's fully grown edges, then give new rates
    /// to every edge whose rate can have changed.
    fn fuse(&mut self) {
        for i in 0..self.fused.len() {
            let Edge { u, v, .. } = self.edges[self.fused[i]];
            for x in [u, v] {
                self.touch(x);
                let root = find(&mut self.parent, x);
                if !self.queued[root] {
                    self.queued[root] = true;
                    self.start_active[root] = self.is_active(root);
                    self.round_roots.push(root);
                }
            }
        }
        for i in 0..self.fused.len() {
            let Edge { u, v, .. } = self.edges[self.fused[i]];
            let root_u = find(&mut self.parent, u);
            let root_v = find(&mut self.parent, v);
            if root_u != root_v {
                self.union(root_u, root_v);
            }
        }
        self.fused.clear();

        // A surviving root whose status flipped changes the rate of every edge leaving it.
        for i in 0..self.round_roots.len() {
            let root = self.round_roots[i];
            if find(&mut self.parent, root) == root
                && self.is_active(root) != self.start_active[root]
            {
                self.update_rates_of_cluster(root);
            }
        }
        // Otherwise only the absorbed nodes' edges can change: to internal, or to a new rate.
        for i in 0..self.rescan.len() {
            let x = self.rescan[i];
            self.rescan_marked[x] = false;
            self.update_rates_at(x);
        }
        self.rescan.clear();
        for i in 0..self.round_roots.len() {
            self.queued[self.round_roots[i]] = false;
        }
        self.round_roots.clear();
    }

    /// Union by size of two distinct roots. The smaller side's frontier nodes are queued for
    /// a rescan before its frontier is appended to the bigger one's.
    fn union(&mut self, a: usize, b: usize) {
        let (big, small) = if self.size[a] >= self.size[b] {
            (a, b)
        } else {
            (b, a)
        };
        let mut x = self.frontier_head[small];
        while x != NO_NODE {
            if !self.rescan_marked[x] {
                self.rescan_marked[x] = true;
                self.rescan.push(x);
            }
            x = self.frontier_next[x];
        }
        self.parent[small] = big;
        self.size[big] += self.size[small];
        self.odd[big] ^= self.odd[small];
        self.has_boundary[big] |= self.has_boundary[small];
        let (head, tail) = (self.frontier_head[small], self.frontier_tail[small]);
        if head != NO_NODE {
            if self.frontier_head[big] == NO_NODE {
                self.frontier_head[big] = head;
            } else {
                self.frontier_next[self.frontier_tail[big]] = head;
            }
            self.frontier_tail[big] = tail;
        }
        self.frontier_head[small] = NO_NODE;
        self.frontier_tail[small] = NO_NODE;
    }

    /// Give new rates to every edge at the frontier nodes of cluster `root`, dropping frontier
    /// nodes whose edges all lie inside the cluster (clusters only grow, so such nodes never
    /// matter again).
    fn update_rates_of_cluster(&mut self, root: usize) {
        let mut previous = NO_NODE;
        let mut x = self.frontier_head[root];
        while x != NO_NODE {
            let next = self.frontier_next[x];
            if self.update_rates_at(x) {
                previous = x;
            } else {
                self.unlink_from_frontier(root, previous, x);
            }
            x = next;
        }
    }

    /// Give each edge at node `x` the rate its ends' clusters imply now. Returns whether any of
    /// them leaves `x`'s cluster.
    fn update_rates_at(&mut self, x: usize) -> bool {
        let root = find(&mut self.parent, x);
        let active = self.is_active(root) as u8;
        let mut leaves_cluster = false;
        for k in self.adj_start[x]..self.adj_start[x + 1] {
            let e = self.adj[k];
            let other_root = find(&mut self.parent, self.edges[e].other(x));
            let rate = if other_root == root {
                0
            } else {
                leaves_cluster = true;
                active + self.is_active(other_root) as u8
            };
            self.set_rate(e, rate);
        }
        leaves_cluster
    }

    /// Change edge `e`'s rate from the current time on, and update its completion time.
    fn set_rate(&mut self, e: usize, rate: u8) {
        if rate == self.rate[e] {
            return;
        }
        let weight = self.edges[e].weight;
        // Record the growth reached so far at the old rate.
        let grown = self.growth[e] as u64 + self.rate[e] as u64 * (self.now - self.grown_at[e]);
        self.growth[e] = grown.min(weight as u64) as u32;
        self.grown_at[e] = self.now;
        self.rate[e] = rate;
        if rate == 0 {
            self.heap_remove(e);
            return;
        }
        if !self.edge_touched[e] {
            self.edge_touched[e] = true;
            self.touched_edges.push(e);
        }
        let done = self.now + ((weight - self.growth[e]) as u64).div_ceil(rate as u64);
        if self.heap_pos[e] == NOT_QUEUED {
            self.heap_pos[e] = self.heap.len();
            self.heap.push((done, e));
            self.sift_up(self.heap.len() - 1);
        } else {
            let i = self.heap_pos[e];
            let before = self.heap[i].0;
            self.heap[i].0 = done;
            if done < before {
                self.sift_up(i);
            } else {
                self.sift_down(i);
            }
        }
    }

    /// Remove `x`, which follows `previous` (or is the head, if `previous` is `NO_NODE`), from
    /// the frontier of `root`.
    fn unlink_from_frontier(&mut self, root: usize, previous: usize, x: usize) {
        let next = self.frontier_next[x];
        if previous == NO_NODE {
            self.frontier_head[root] = next;
        } else {
            self.frontier_next[previous] = next;
        }
        if next == NO_NODE {
            self.frontier_tail[root] = previous;
        }
        self.frontier_next[x] = NO_NODE;
    }

    /// Take edge `e` out of the heap, if it is there.
    fn heap_remove(&mut self, e: usize) {
        let i = self.heap_pos[e];
        if i == NOT_QUEUED {
            return;
        }
        self.heap_pos[e] = NOT_QUEUED;
        let last = self
            .heap
            .pop()
            .expect("a queued edge means the heap is not empty");
        if i < self.heap.len() {
            self.heap[i] = last;
            self.heap_pos[last.1] = i;
            self.sift_up(i);
            self.sift_down(self.heap_pos[last.1]);
        }
    }

    /// Move the entry at heap index `i` up while it is smaller than its parent.
    fn sift_up(&mut self, mut i: usize) {
        while i > 0 {
            let parent = (i - 1) / 2;
            if self.heap[i] >= self.heap[parent] {
                break;
            }
            self.swap_heap(i, parent);
            i = parent;
        }
    }

    /// Move the entry at heap index `i` down while a child is smaller.
    fn sift_down(&mut self, mut i: usize) {
        loop {
            let (left, right) = (2 * i + 1, 2 * i + 2);
            let mut smallest = i;
            if left < self.heap.len() && self.heap[left] < self.heap[smallest] {
                smallest = left;
            }
            if right < self.heap.len() && self.heap[right] < self.heap[smallest] {
                smallest = right;
            }
            if smallest == i {
                return;
            }
            self.swap_heap(i, smallest);
            i = smallest;
        }
    }

    fn swap_heap(&mut self, i: usize, j: usize) {
        self.heap.swap(i, j);
        self.heap_pos[self.heap[i].1] = i;
        self.heap_pos[self.heap[j].1] = j;
    }

    /// Stage 2: peel a spanning forest of the fully grown edges and return the correction's
    /// observable mask.
    fn peel(&mut self) -> u64 {
        let boundary = self.num_detectors;
        if self.touched[boundary] {
            self.visit_tree(boundary);
        }
        for i in 0..self.touched_nodes.len() {
            let x = self.touched_nodes[i];
            if !self.visited[x] {
                self.visit_tree(x);
            }
        }

        let mut correction = 0;
        for i in (0..self.order.len()).rev() {
            let x = self.order[i];
            let e = self.tree_edge[x];
            if e != NO_EDGE && self.syndrome[x] {
                self.syndrome[x] = false;
                let parent = self.edges[e].other(x);
                self.syndrome[parent] ^= true;
                correction ^= self.edges[e].obs_mask;
            }
        }
        correction
    }

    /// Breadth-first search over fully grown edges from `root`, recording each node's tree edge
    /// and appending nodes to `order`.
    fn visit_tree(&mut self, root: usize) {
        self.visited[root] = true;
        let mut head = self.order.len();
        self.order.push(root);
        while head < self.order.len() {
            let x = self.order[head];
            head += 1;
            for k in self.adj_start[x]..self.adj_start[x + 1] {
                let e = self.adj[k];
                if self.growth[e] != self.edges[e].weight {
                    continue;
                }
                let y = self.edges[e].other(x);
                if !self.visited[y] {
                    self.visited[y] = true;
                    self.tree_edge[y] = e;
                    self.order.push(y);
                }
            }
        }
    }

    /// Undo every change this call made, touching only the entries it changed.
    fn reset(&mut self) {
        let boundary = self.num_detectors;
        for &x in &self.touched_nodes {
            self.parent[x] = x;
            self.size[x] = 1;
            self.odd[x] = false;
            self.has_boundary[x] = x == boundary;
            self.frontier_head[x] = NO_NODE;
            self.frontier_tail[x] = NO_NODE;
            self.frontier_next[x] = NO_NODE;
            self.syndrome[x] = false;
            self.touched[x] = false;
            self.tree_edge[x] = NO_EDGE;
            self.visited[x] = false;
        }
        for &e in &self.touched_edges {
            self.growth[e] = 0;
            self.grown_at[e] = 0;
            self.rate[e] = 0;
            self.heap_pos[e] = NOT_QUEUED;
            self.edge_touched[e] = false;
        }
        self.touched_nodes.clear();
        self.touched_edges.clear();
        self.heap.clear();
        self.now = 0;
        self.order.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(u: usize, v: usize, weight: u32, obs_mask: u64) -> Edge {
        Edge {
            u,
            v,
            weight,
            obs_mask,
        }
    }

    /// A chain `boundary - 0 - 1 - 2 - boundary`; only the left boundary edge flips L0.
    fn chain() -> Decoder {
        let b = 3;
        Decoder::new(
            3,
            vec![
                edge(0, b, 10, 1),
                edge(0, 1, 10, 0),
                edge(1, 2, 10, 0),
                edge(2, b, 10, 0),
            ],
        )
    }

    #[test]
    fn empty_syndrome_returns_zero() {
        assert_eq!(chain().decode(&[]), 0);
    }

    #[test]
    fn single_defect_next_to_boundary_matches_to_boundary() {
        let mut decoder = chain();
        assert_eq!(decoder.decode(&[0]), 1);
        assert_eq!(decoder.decode(&[2]), 0);
    }

    #[test]
    fn two_adjacent_defects_match_each_other() {
        let mut decoder = chain();
        assert_eq!(decoder.decode(&[0, 1]), 0);
        assert_eq!(decoder.decode(&[1, 2]), 0);
    }

    #[test]
    fn lighter_path_wins() {
        // Defect 0 can reach the boundary directly (weight 30, flips L0) or through 1
        // (10 + 10, no flip). The lighter path should be chosen.
        let b = 2;
        let mut decoder = Decoder::new(
            2,
            vec![edge(0, b, 30, 1), edge(0, 1, 10, 0), edge(1, b, 10, 0)],
        );
        assert_eq!(decoder.decode(&[0]), 0);
    }

    #[test]
    fn listing_a_defect_twice_cancels_it() {
        assert_eq!(chain().decode(&[0, 0]), 0);
    }

    #[test]
    fn defect_on_isolated_detector_returns_without_hanging() {
        let mut decoder = Decoder::new(2, vec![edge(0, 2, 10, 1)]);
        assert_eq!(decoder.decode(&[1]), 0);
        assert_eq!(decoder.decode(&[0, 1]), 1);
    }

    #[test]
    fn reused_decoder_matches_fresh_decoder() {
        let syndromes: [&[usize]; 5] = [&[0], &[0, 1], &[], &[2], &[0, 2]];
        let mut reused = chain();
        for syndrome in syndromes {
            assert_eq!(
                reused.decode(syndrome),
                chain().decode(syndrome),
                "{syndrome:?}"
            );
        }
    }

    /// The capacity of every growable work list. A `Vec` that had to grow would have a new,
    /// larger capacity, so unchanged capacities mean `decode` did not reallocate them.
    fn capacities(decoder: &Decoder) -> [usize; 7] {
        [
            decoder.touched_nodes.capacity(),
            decoder.touched_edges.capacity(),
            decoder.heap.capacity(),
            decoder.fused.capacity(),
            decoder.round_roots.capacity(),
            decoder.rescan.capacity(),
            decoder.order.capacity(),
        ]
    }

    #[test]
    fn decode_never_grows_its_work_lists() {
        // A 6 x 6 grid with every border node also joined to the boundary: dense enough for
        // big clusters, many merges and many edges fusing in one round.
        let side = 6;
        let n = side * side;
        let mut edges = Vec::new();
        for r in 0..side {
            for c in 0..side {
                let x = r * side + c;
                if c + 1 < side {
                    edges.push(edge(x, x + 1, 7 + (x as u32 % 5), 0));
                }
                if r + 1 < side {
                    edges.push(edge(x, x + side, 9 + (x as u32 % 3), 0));
                }
                if r == 0 || c == 0 || r + 1 == side || c + 1 == side {
                    edges.push(edge(x, n, 11, (x % 2) as u64));
                }
            }
        }
        let mut decoder = Decoder::new(n, edges);
        let before = capacities(&decoder);
        // Deterministic pseudo-random syndromes, from sparse to every detector at once.
        let mut state = 12345u64;
        let mut defects = Vec::with_capacity(n);
        for density in [2, 5, 10, 25, 50, 100] {
            for _ in 0..200 {
                defects.clear();
                for x in 0..n {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    if (state >> 33) % 100 < density {
                        defects.push(x);
                    }
                }
                decoder.decode(&defects);
                assert_eq!(capacities(&decoder), before, "density {density}%");
            }
        }
    }

    #[test]
    #[should_panic(expected = "above the boundary node")]
    fn edge_beyond_boundary_panics() {
        Decoder::new(1, vec![edge(0, 2, 10, 0)]);
    }

    #[test]
    #[should_panic(expected = "out of range")]
    fn defect_out_of_range_panics() {
        // Index 3 is the boundary, which is not a detector.
        chain().decode(&[3]);
    }
}
