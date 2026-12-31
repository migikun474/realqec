"""Type stubs for the Rust extension module built from `crates/uf_py`."""

import numpy as np
import numpy.typing as npt

__version__: str

class UFDecoder:
    def __init__(self, num_detectors: int, edges: list[tuple[int, int, float, int]]) -> None: ...
    @property
    def num_detectors(self) -> int: ...
    def decode(self, syndrome: npt.NDArray[np.bool_]) -> int: ...
    def decode_batch(
        self, packed: npt.NDArray[np.uint8], threads: int = 1
    ) -> npt.NDArray[np.uint64]: ...
