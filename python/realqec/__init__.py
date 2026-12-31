"""realqec: a Union-Find QEC decoder in Rust, with Python bindings."""

from realqec._core import __version__
from realqec.uf import UFDecoder

__all__ = ["UFDecoder", "__version__"]
