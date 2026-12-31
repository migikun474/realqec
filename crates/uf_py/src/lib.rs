//! PyO3 bindings that expose the `uf_decoder` crate to Python as `realqec._core`.

use pyo3::prelude::*;

/// The compiled extension module, imported by `realqec/__init__.py`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", uf_decoder::VERSION)?;
    Ok(())
}
