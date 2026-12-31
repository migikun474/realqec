"""The Union-Find decoder, with a constructor from Stim detector error models."""

from typing import Self

import stim

from realqec._core import UFDecoder as _CoreUFDecoder
from realqec.dem_graph import dem_to_matching_graph


class UFDecoder(_CoreUFDecoder):
    """Union-Find decoder implemented in Rust (`crates/uf_decoder`).

    `UFDecoder(num_detectors, edges)` takes `(u, v, p, obs_mask)` edges, with node
    `num_detectors` as the boundary. `decode(syndrome)` takes one boolean shot and returns an
    integer observable mask; `decode_batch(packed)` takes Stim bit-packed shots and returns a
    `uint64` mask per shot.
    """

    @classmethod
    def from_dem(cls, dem: stim.DetectorErrorModel) -> Self:
        """Build a decoder from a DEM made with `decompose_errors=True`."""
        graph = dem_to_matching_graph(dem)
        return cls(graph.num_detectors, graph.edges)
