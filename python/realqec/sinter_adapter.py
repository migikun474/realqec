"""The Union-Find decoder as a custom `sinter` decoder.

Written against sinter 1.16, whose custom-decoder interface is `sinter.Decoder` with
`compile_decoder_for_dem(*, dem)` returning a `sinter.CompiledDecoder` with
`decode_shots_bit_packed(*, bit_packed_detection_event_data)`.

Use it as `sinter.collect(..., decoders=["uf"], custom_decoders=sinter_decoders())`.
"""

import numpy as np
import sinter
import stim

from realqec.analysis import masks_to_packed
from realqec.uf import UFDecoder


class CompiledUnionFind(sinter.CompiledDecoder):
    """A `UFDecoder` built for one detector error model."""

    def __init__(self, decoder: UFDecoder, num_observables: int) -> None:
        self.decoder = decoder
        self.num_observables = num_observables

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        # sinter promises contiguous rows, not a contiguous array; decode_batch needs both.
        packed = np.ascontiguousarray(bit_packed_detection_event_data)
        return masks_to_packed(self.decoder.decode_batch(packed), self.num_observables)


class UnionFindDecoder(sinter.Decoder):
    """Sinter entry point. Holds no state, so it pickles cheaply into worker processes."""

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> CompiledUnionFind:
        return CompiledUnionFind(UFDecoder.from_dem(dem), dem.num_observables)


def sinter_decoders() -> dict[str, sinter.Decoder]:
    """The custom decoders this package provides, keyed by the name to pass to sinter."""
    return {"uf": UnionFindDecoder()}
