"""Convert a Stim detector error model (DEM) into a matching graph.

Nodes are the DEM's detectors `0..num_detectors-1` plus one boundary node with index
`num_detectors`. Each edge is one way that a single error can flip either two detectors, or
one detector and the boundary, together with the logical observables that error flips.
"""

from dataclasses import dataclass
from typing import NamedTuple

import stim


class Edge(NamedTuple):
    """A matching-graph edge: endpoints `u < v`, error probability `p`, flipped observables."""

    u: int
    v: int
    p: float
    obs_mask: int


@dataclass(frozen=True)
class MatchingGraph:
    """Detectors `0..num_detectors-1`, a boundary node `num_detectors`, and merged edges."""

    num_detectors: int
    edges: list[Edge]

    @property
    def boundary(self) -> int:
        """The index of the boundary node."""
        return self.num_detectors


def merge_probabilities(p1: float, p2: float) -> float:
    """Probability that exactly one of two independent errors happens (so the edge flips)."""
    return p1 * (1 - p2) + p2 * (1 - p1)


def dem_to_matching_graph(dem: stim.DetectorErrorModel) -> MatchingGraph:
    """Build a matching graph from a DEM made with `decompose_errors=True`.

    Each `^`-separated component of an error becomes its own edge with that error's
    probability. Parallel edges are merged with `merge_probabilities`; they must flip the
    same observables. A component with zero or more than two detectors raises `ValueError`.
    """
    boundary = dem.num_detectors
    merged: dict[tuple[int, int], tuple[float, int]] = {}
    for instruction in dem.flattened():
        if instruction.type != "error":
            continue
        p = instruction.args_copy()[0]
        for detectors, obs_mask in _components(instruction):
            u, v = _endpoints(detectors, boundary, instruction)
            if (u, v) in merged:
                old_p, old_mask = merged[(u, v)]
                if old_mask != obs_mask:
                    raise ValueError(
                        f"parallel edges ({u}, {v}) flip different observables "
                        f"({old_mask:#b} vs {obs_mask:#b}); last seen in: {instruction}"
                    )
                merged[(u, v)] = (merge_probabilities(old_p, p), obs_mask)
            else:
                merged[(u, v)] = (p, obs_mask)
    edges = [Edge(u, v, p, mask) for (u, v), (p, mask) in sorted(merged.items())]
    return MatchingGraph(num_detectors=dem.num_detectors, edges=edges)


def _components(
    instruction: stim.DemInstruction,
) -> list[tuple[list[int], int]]:
    """Split an error into its `^`-separated components as (detectors, obs_mask) pairs."""
    components: list[tuple[list[int], int]] = []
    detectors: list[int] = []
    obs_mask = 0
    for target in instruction.targets_copy():
        if target.is_separator():
            components.append((detectors, obs_mask))
            detectors, obs_mask = [], 0
        elif target.is_relative_detector_id():
            detectors.append(target.val)
        elif target.is_logical_observable_id():
            obs_mask ^= 1 << target.val
    components.append((detectors, obs_mask))
    return components


def _endpoints(
    detectors: list[int], boundary: int, instruction: stim.DemInstruction
) -> tuple[int, int]:
    """Turn a component's detectors into an ordered edge, using the boundary for one."""
    if len(detectors) == 1:
        return detectors[0], boundary
    if len(detectors) == 2:
        u, v = sorted(detectors)
        return u, v
    raise ValueError(
        f"error component with {len(detectors)} detectors {detectors} is not a graph edge; "
        f"in: {instruction}"
    )


def graph_to_dem(graph: MatchingGraph) -> stim.DetectorErrorModel:
    """Write a matching graph back out as a graphlike DEM, one `error` per edge.

    Boundary edges become single-detector errors. Every detector is declared, so the DEM keeps
    `graph.num_detectors` detectors even when some have no edges. `dem_to_matching_graph`
    applied to the result gives `graph` back.
    """
    lines = []
    for edge in graph.edges:
        targets = [f"D{edge.u}"] if edge.v == graph.boundary else [f"D{edge.u}", f"D{edge.v}"]
        targets += [f"L{i}" for i in range(64) if edge.obs_mask >> i & 1]
        lines.append(f"error({edge.p!r}) {' '.join(targets)}")
    lines += [f"detector D{d}" for d in range(graph.num_detectors)]
    return stim.DetectorErrorModel("\n".join(lines))
