"""Estimate matching-graph edge probabilities from detection events: the p_ij method.

Source: Z. Chen, K. J. Satzinger et al. (Google Quantum AI), "Exponential suppression of bit or
phase flip errors with repetitive error correction", Nature 595, 383-387 (2021),
arXiv:2102.06132, supplementary Section VI. Checked against that text on 2026-12-31.

- An edge between detectors i and j uses Eq. (S11):
      p_ij = 1/2 - 1/2 sqrt(1 - 4 (<x_i x_j> - <x_i><x_j>) / (1 - 2<x_i> - 2<x_j> + 4<x_i x_j>))
- A boundary edge at detector i is then solved from 1 - 2<x_i> = prod_e (1 - 2 p_e) over every
  edge e at i. This is the paper's (S14)-(S16), rewritten as a product using
  1 - 2(p + q - 2pq) = (1 - 2p)(1 - 2q).

Both assume independent errors that each fire at most two detectors. The paper notes the
boundary procedure is only approximate and that it used a slightly different, undescribed one
in practice.

Estimates are clipped to [P_MIN, P_MAX]. That includes noisy cases where the square root's
argument is negative (no real solution, counted as clipped high) or an estimate is <= 0.
"""

from dataclasses import dataclass

import numpy as np

from realqec.dem_graph import Edge, MatchingGraph

P_MIN = 1e-6
P_MAX = 0.49


@dataclass(frozen=True)
class ClipCounts:
    """How many edge estimates were clipped, and why."""

    low: int
    high: int
    no_real_solution: int

    @property
    def total(self) -> int:
        """All clipped edges; `no_real_solution` edges are also counted in `high`."""
        return self.low + self.high


def pair_probability(x_i: np.ndarray, x_j: np.ndarray, x_ij: np.ndarray) -> np.ndarray:
    """Eq. (S11). NaN where the square root has no real value."""
    covariance = x_ij - x_i * x_j
    denominator = 1 - 2 * x_i - 2 * x_j + 4 * x_ij
    with np.errstate(invalid="ignore", divide="ignore"):
        return 0.5 - 0.5 * np.sqrt(1 - 4 * covariance / denominator)


# Detector columns unpacked at a time when turning shots into per-detector bitsets.
_COLUMN_BYTES = 256
# Edges handled at a time when counting coincidences.
_EDGE_CHUNK = 4096


def detector_bitsets(packed: np.ndarray, num_detectors: int) -> np.ndarray:
    """Transpose bit-packed shots into one packed bitset per detector, shape
    `(num_detectors, ceil(shots / 8))`, without unpacking every shot at once."""
    shots = packed.shape[0]
    rows = np.empty((num_detectors, (shots + 7) // 8), dtype=np.uint8)
    for start in range(0, packed.shape[1], _COLUMN_BYTES):
        chunk = np.unpackbits(packed[:, start : start + _COLUMN_BYTES], axis=1, bitorder="little")
        first, last = 8 * start, min(8 * start + chunk.shape[1], num_detectors)
        rows[first:last] = np.packbits(chunk[:, : last - first].T, axis=1)
    return rows


def edge_statistics(
    packed: np.ndarray, num_detectors: int, us: np.ndarray, vs: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """<x_i> for every detector, and <x_u x_v> for each pair (us[k], vs[k]).

    Counts coincidences with bitwise AND and popcount on per-detector bitsets, so memory grows
    with the number of edges, not with the square of the number of detectors. The counts are
    exact integers, so the averages equal those of a dense computation.
    """
    shots = packed.shape[0]
    rows = detector_bitsets(packed, num_detectors)
    mean = np.bitwise_count(rows).sum(axis=1, dtype=np.int64) / shots
    pair_mean = np.empty(len(us))
    for start in range(0, len(us), _EDGE_CHUNK):
        u, v = us[start : start + _EDGE_CHUNK], vs[start : start + _EDGE_CHUNK]
        both = np.bitwise_count(rows[u] & rows[v]).sum(axis=1, dtype=np.int64)
        pair_mean[start : start + _EDGE_CHUNK] = both / shots
    return mean, pair_mean


def estimate_edge_probabilities(
    graph: MatchingGraph, packed: np.ndarray
) -> tuple[MatchingGraph, ClipCounts]:
    """Re-estimate every edge probability of `graph` from bit-packed detection events.

    Endpoints and observable masks are kept; only `p` changes. Pair edges are estimated first,
    then each boundary edge from its detector's other (clipped) edges.
    """
    n, boundary = graph.num_detectors, graph.boundary
    edges = list(graph.edges)
    p = np.empty(len(edges))
    pair = np.array([e.v != boundary for e in edges], dtype=bool)
    us = np.array([e.u for e in edges], dtype=np.int64)
    vs = np.array([e.v if e.v != boundary else e.u for e in edges], dtype=np.int64)
    mean, pair_mean = edge_statistics(packed, n, us[pair], vs[pair])
    p[pair] = pair_probability(mean[us[pair]], mean[vs[pair]], pair_mean)
    no_real = int(np.count_nonzero(np.isnan(p[pair])))
    p[pair] = np.where(np.isnan(p[pair]), P_MAX, p[pair])
    low = int(np.count_nonzero(p[pair] < P_MIN))
    high = int(np.count_nonzero(p[pair] > P_MAX))
    p[pair] = np.clip(p[pair], P_MIN, P_MAX)

    # Product of (1 - 2 p_e) over the pair edges at each detector.
    others = np.ones(n)
    np.multiply.at(others, us[pair], 1 - 2 * p[pair])
    np.multiply.at(others, vs[pair], 1 - 2 * p[pair])
    at = us[~pair]
    boundary_p = 0.5 * (1 - (1 - 2 * mean[at]) / others[at])
    low += int(np.count_nonzero(~(boundary_p >= P_MIN)))
    high += int(np.count_nonzero(boundary_p > P_MAX))
    p[~pair] = np.clip(np.nan_to_num(boundary_p, nan=P_MIN), P_MIN, P_MAX)

    estimated = [Edge(e.u, e.v, float(q), e.obs_mask) for e, q in zip(edges, p, strict=True)]
    counts = ClipCounts(low=low, high=high + no_real, no_real_solution=no_real)
    return MatchingGraph(num_detectors=n, edges=estimated), counts
