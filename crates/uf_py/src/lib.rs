//! PyO3 bindings that expose the `uf_decoder` crate to Python as `realqec._core`.

#![forbid(unsafe_code)]

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use uf_decoder::{Decoder, Edge, weight_from_probability};

/// Union-Find decoder over a matching graph.
///
/// `UFDecoder(num_detectors, edges)` takes the detector count and a list of
/// `(u, v, p, obs_mask)` edges. Node `num_detectors` is the boundary. Each probability `p`
/// must be in `(0, 0.5)` and becomes the weight `round(1000 · ln((1 − p) / p))`.
#[pyclass(subclass, module = "realqec._core")]
struct UFDecoder {
    decoder: Decoder,
    /// Reused buffer for the fired detectors of one shot.
    defects: Vec<usize>,
}

/// Convert Python edge tuples into decoder edges, naming the first bad edge in the error.
fn to_edges(num_detectors: usize, edges: Vec<(usize, usize, f64, u64)>) -> PyResult<Vec<Edge>> {
    edges
        .into_iter()
        .enumerate()
        .map(|(i, (u, v, p, obs_mask))| {
            let bad = |why: String| PyValueError::new_err(format!("edge {i} ({u}, {v}): {why}"));
            if u > num_detectors || v > num_detectors {
                return Err(bad(format!(
                    "endpoints must be at most num_detectors = {num_detectors} (the boundary)"
                )));
            }
            if u == v {
                return Err(bad("an edge must join two different nodes".into()));
            }
            let weight = weight_from_probability(p).map_err(|e| bad(e.to_string()))?;
            Ok(Edge {
                u,
                v,
                weight,
                obs_mask,
            })
        })
        .collect()
}

/// Append the indices of the set bits of one bit-packed shot (Stim's little-endian `b8`
/// layout: bit `k` of byte `j` is detector `8j + k`). Padding bits past `num_detectors` are
/// ignored.
fn unpack_defects(row: &[u8], num_detectors: usize, defects: &mut Vec<usize>) {
    defects.clear();
    for (j, &byte) in row.iter().enumerate() {
        let mut bits = byte;
        while bits != 0 {
            let detector = 8 * j + bits.trailing_zeros() as usize;
            if detector < num_detectors {
                defects.push(detector);
            }
            bits &= bits - 1;
        }
    }
}

#[pymethods]
impl UFDecoder {
    #[new]
    fn new(num_detectors: usize, edges: Vec<(usize, usize, f64, u64)>) -> PyResult<Self> {
        let edges = to_edges(num_detectors, edges)?;
        Ok(Self {
            decoder: Decoder::new(num_detectors, edges),
            defects: Vec::new(),
        })
    }

    /// The number of detectors; the boundary node has this index.
    #[getter]
    fn num_detectors(&self) -> usize {
        self.decoder.num_detectors()
    }

    /// Decode one shot, given as a boolean array with one entry per detector. Returns the
    /// predicted observable flips as an integer bit mask.
    fn decode(&mut self, syndrome: PyReadonlyArray1<'_, bool>) -> PyResult<u64> {
        let num_detectors = self.decoder.num_detectors();
        let syndrome = syndrome.as_array();
        if syndrome.len() != num_detectors {
            return Err(PyValueError::new_err(format!(
                "syndrome has {} entries but the decoder has {num_detectors} detectors",
                syndrome.len()
            )));
        }
        self.defects.clear();
        self.defects.extend(
            syndrome
                .iter()
                .enumerate()
                .filter(|&(_, &fired)| fired)
                .map(|(i, _)| i),
        );
        Ok(self.decoder.decode(&self.defects))
    }

    /// Decode many bit-packed shots, shape `(shots, ceil(num_detectors / 8))`, in Stim's
    /// little-endian `b8` layout. Returns one `uint64` observable mask per shot. The GIL is
    /// released while decoding.
    ///
    /// `threads` sets how many threads decode: 1 (the default) decodes on the calling thread,
    /// 0 uses one per CPU, and n > 1 uses n. Each thread works on its own copy of the decoder,
    /// so the results do not depend on the thread count.
    #[pyo3(signature = (packed, threads = 1))]
    fn decode_batch<'py>(
        &mut self,
        py: Python<'py>,
        packed: PyReadonlyArray2<'py, u8>,
        threads: usize,
    ) -> PyResult<Bound<'py, PyArray1<u64>>> {
        let num_detectors = self.decoder.num_detectors();
        let row_bytes = num_detectors.div_ceil(8);
        let (shots, columns) = packed.as_array().dim();
        if columns != row_bytes {
            return Err(PyValueError::new_err(format!(
                "packed shots have {columns} bytes per row but {num_detectors} detectors \
                 need {row_bytes}"
            )));
        }
        let data = packed
            .as_slice()
            .map_err(|_| PyValueError::new_err("packed shots must be a C-contiguous array"))?;
        if row_bytes == 0 {
            return Ok(vec![0u64; shots].into_pyarray(py));
        }

        if threads == 1 {
            let decoder = &mut self.decoder;
            let defects = &mut self.defects;
            let predictions = py.detach(|| {
                data.chunks_exact(row_bytes)
                    .map(|row| {
                        unpack_defects(row, num_detectors, defects);
                        decoder.decode(defects)
                    })
                    .collect::<Vec<u64>>()
            });
            return Ok(predictions.into_pyarray(py));
        }

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| {
                PyValueError::new_err(format!("could not start {threads} threads: {e}"))
            })?;
        let template = &self.decoder;
        let predictions = py.detach(|| {
            pool.install(|| {
                data.par_chunks_exact(row_bytes)
                    .map_init(
                        || (template.clone(), Vec::new()),
                        |(decoder, defects), row| {
                            unpack_defects(row, num_detectors, defects);
                            decoder.decode(defects)
                        },
                    )
                    .collect::<Vec<u64>>()
            })
        });
        Ok(predictions.into_pyarray(py))
    }
}

/// The compiled extension module, imported by `realqec/__init__.py`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", uf_decoder::VERSION)?;
    m.add_class::<UFDecoder>()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unpack_reads_little_endian_bits_and_drops_padding() {
        let mut defects = Vec::new();
        // Byte 0 = 0b0000_0101 -> detectors 0 and 2; byte 1 = 0b1000_0010 -> 9 and 15.
        unpack_defects(&[0b0000_0101, 0b1000_0010], 12, &mut defects);
        // Detector 15 is padding when there are only 12 detectors.
        assert_eq!(defects, vec![0, 2, 9]);
    }
}
