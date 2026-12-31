# CLAUDE.md — realqec

`realqec` is a Union-Find quantum error correction (QEC) decoder written in Rust, with Python bindings. It is benchmarked under realistic simulated noise and on Google's published hardware data, including edge weights learned from that data.

The owner is Sai (Amirishetty Sai Vignesh). This is a portfolio project, and every line of it may be discussed in an interview, so clarity beats cleverness.

## How to work

- **The plan:** `IMPLEMENTATION_PLAN.md` is the spec. `IMPLEMENTATION_LOG.md` records progress and is the source of truth for what is done.
- **The loop for every session:**
  1. Read the log.
  2. Read the plan's Overview.
  3. Read the next phase in full.
  4. Implement only that phase.
- **Do not pull work forward from later phases.**
- **Ambiguity:** if the phase leaves something open, finish everything that is clear, then stop. Ask all the open questions together. Do not quietly choose a default.
- **When a phase ends**, run:
  - `cargo fmt --check`
  - `cargo clippy -- -D warnings`
  - `cargo test`
  - `maturin develop`
  - `pytest`
  - `ruff check .`
- Mark a phase Complete in the log only when all of those pass. Then write the log entry: what was built, files touched, key decisions, and how it was verified.
- **The phase-end check-in:** give Sai a short summary in plain language and wait for the go-ahead before starting the next phase.

## Learning notes

Sai is new to the stabilizer formalism. At the end of every phase, add a section to `docs/learning_notes.md`:

- **What this phase does**, in plain language.
- **The one idea Sai should be able to explain in an interview.**
- **A tiny worked example.**

Build up in small pieces. Start from classical repetition codes, and introduce stabilizers only when Phase 3 needs them.

## Code rules

- **Rust:**
  - no `unsafe`
  - no allocation inside `decode` once it has warmed up
  - documentation comments on every public item
- **Python:** type hints, small functions, `numpy` arrays at the boundaries.
- Every bug fix comes with a test that fails before the fix.
- Do not add a dependency without saying why in the log entry.

## Data and results

- Datasets go in `data/`, which is git-ignored. Never commit raw data.
- Every figure and table is produced by a script in `scripts/`, which writes to `figures/` or `results/`. Never edit figures or numbers by hand.
- Record the random seeds, shot counts and package versions in each results file's metadata.

## Honesty rules

- Never fabricate or estimate results. If a run hasn't happened, the number doesn't exist.
- Facts taken from papers (formulas, noise-model rates, dataset formats) are cited with authors, year and title, and checked against the source. If you cannot find the source, stop and ask; do not fill in from memory.
- Read the dataset's README before writing loaders (Phase 4). Do not assume file formats.
- Describe novelty honestly relative to arXiv 2609.04557 and other prior work.

## Git

- Small commits with clear messages in the conventional-commit style (`feat(uf): ...`, `test(pij): ...`, `docs: ...`).
- **Do not add `Co-Authored-By` trailers or any AI or Claude attribution** to commits, pull requests or files. Commits are Sai's.
- Never force-push, rewrite published history or push to `main` without Sai asking.
- Ask before any download larger than 1 GB.
