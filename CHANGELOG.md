# Changelog

All notable changes to `bpath-bio` are documented in this file.

## [0.2.0] - 2026-12-17

### Scientific Rigor & Reproducibility
- **Exact Guney et al. (2016) proximity mode (`BPATH_BIO_DC_GUNEY`)**: added as the default proximity mode, averaging closest distances over drug targets $T$ (`(1/|T|) * sum_{t in T} (d0(t) + min_{s in D} d(t, s))`) in a single multi-source `bpath_solve_ws` call (supporting both undirected and directed graphs via `rev_csr`). Preserved the previous disease-centric variant as `BPATH_BIO_DC_DISEASE_CENTRIC`.
- **Zero-leakage FDA benchmark panel (`data/fda_panel.json`)**: eliminated all target/disease gene overlap across all 64 pairs in the 8x8 FDA panel (`|T_i ∩ D_j| = 0`), enforced programmatically in `tools/bench_bio.py`, and added 10,000-resample stratified bootstrap 95% confidence intervals for AUROC.
- **Text-mining-free STRING channel support**: added `--channels` (e.g. `experimental,database`) with official STRING prior-corrected channel combination and SHA-256 verification in `tools/fetch_string.py`.
- **Bare-metal CachyOS benchmarks**: replaced prior WSL2 measurements with bare-metal Linux (CachyOS, AMD Ryzen 7 255) results including full hardware, compiler, and provenance metadata in `results/string_v12_results.json`.

### C99 Engine & CLI Hardening
- Checked every `pthread_create` return value (`BPATH_BIO_ERR_THREAD`) and joined only created threads; single-thread calls execute inline without spawning threads.
- Rejected duplicate node IDs (`BPATH_BIO_ERR_DUPLICATE`) across all node-set inputs and added defensive bounds checks in `sample_degree_matched`.
- Hardened the `BPBIO001` binary loader with explicit little-endian decoding, file-size and overflow validation, embedded-NUL rejection, an in-memory `bpath_bio_graph_load_mem` API, and an O(1) FNV-1a symbol hash table.
- Rejected zero-weight (`p = 1.0`) graphs in `bpath_bio_betweenness` (`BPATH_BIO_ERR_BAD_PROB`) to guarantee Brandes shortest-path DAG acyclicity.
- Made `bpath_bio_betweenness` bit-identical across any thread count via fixed-tile deterministic reduction.
- Fixed `bpath_bio_reconstruct_path` to return `BPATH_BIO_ERR_TRUNCATED` with full required length instead of truncating silently, and fixed `min_confidence == 1.0` boundary handling.
- Hardened `bpath_bio_cli`: dynamic vectors (no fixed 128/256 limits), checked allocations, strict option validation, unmapped-symbol warnings, proper JSON control-character escaping, `--mode guney|disease`, and fixed top-single-KO fallback selection.

### Formal Verification, Testing & Tooling
- Expanded `lean/Bio.lean` to 13 machine-checked real-arithmetic theorems (adding minimum-path knockout monotonicity, Guney single-call and undirected symmetry theorems, and Brandes tight-walk DAG acyclicity) with explicit scope documentation.
- Expanded `tests/test_bpath_bio.c` with binary loader, error-path, duplicate, directed/bounded Brandes, and randomized Floyd-Warshall / reference-Brandes oracle property tests.
- Added Clang libFuzzer target (`fuzz/fuzz_load_bin.c`), CMake `install()`/`find_package` export, CI lint/fuzz/static-analysis gates, `CITATION.cff`, and `CONTRIBUTING.md`.

## [0.1.0] - 2026-12-17

- Initial release: C99/pthreads Network Medicine engine on `danalec/bpath`, STRING v12 validation, and 9 Lean 4 theorems.
