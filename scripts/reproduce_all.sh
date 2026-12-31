#!/usr/bin/env bash
# Regenerate every figure and table in figures/ and results/.
#
# Run from the repository root, in an environment where `maturin develop --extras dev` has
# been run (see README.md). Downloads the 315.5 MB Google dataset into data/ if it is not
# already there. Takes about 20 minutes on a 16-thread laptop (keep it awake: a suspend
# stretches the wall-clock time). WILLOW=1 adds the Willow stretch phase (5.7 GB, over an hour).
#
# Numbers from sinter-sampled scripts (fig_rep_threshold, fig_surface_ler, surface_threshold,
# surface_si1000, biased_xzzx)
# agree with the committed ones statistically, not shot for shot: sinter takes no seed. The
# seeded scripts reproduce their error counts exactly. Timing depends on the machine.
set -euo pipefail

cd "$(dirname "$0")/.."

if ! python -c "import realqec" 2>/dev/null; then
    echo "realqec is not importable: activate the virtual environment and run" >&2
    echo "  maturin develop --extras dev" >&2
    exit 1
fi

run() {
    echo "== $* =="
    local start=$SECONDS
    "$@"
    echo "== done in $((SECONDS - start)) s =="
}

# Phase 1: repetition code under three noise models (sinter).
run python scripts/fig_rep_threshold.py
# Phase 2: Union-Find vs PyMatching on the repetition code (seeded).
run python scripts/fig_rep_uf_vs_mwpm.py
# Phase 3: surface code per-round error, threshold (sinter), then timing on an idle machine.
run python scripts/fig_surface_ler.py
run python scripts/surface_threshold.py
run python scripts/surface_si1000.py
run python scripts/decode_timing.py
# Phases 4 and 5: Google 2023 hardware data (seeded).
run python scripts/download_google_2023.py
run python scripts/google_baseline.py
run python scripts/google_heldout.py
# Stretch phases: S3 thread scaling (idle machine), S2 XZZX vs CSS under biased noise.
run python scripts/decode_threads.py
run python scripts/biased_xzzx.py
# Stretch phase S1 (Willow) only when asked: it downloads 5.7 GB and takes over an hour.
if [ "${WILLOW:-0}" = "1" ]; then
    run python scripts/download_willow.py
    run python scripts/willow_heldout.py
else
    echo "== skipping Willow (S1); run with WILLOW=1 to include it =="
fi

echo "All figures and tables regenerated in $SECONDS s."
