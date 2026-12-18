# Changelog

All notable changes to `bpath-bio` are documented in this file.

## [0.3.0] - 2026-12-18

### `bpath` v0.2.0 Engine Upgrade & New Network Medicine Capabilities
- **Upgraded `deps/bpath` to `v0.2.0` (`e191fb3`)**: enabled runtime `CPUID + OSXSAVE + XGETBV(0)` SIMD kernel dispatch (`avx512`, `avx2`, `simd128`, `swar_pipe`, `swar`, `scalar` via `bpath_bio_detected_kernel_str()` and CLI `--kernel`), reengineered `Radix16` `occ[4]` bitmaps, $O(1)$ single-seed setup, 2-slot graph cache, and Fat LTO (`-flto=auto` / `-flto -fuse-ld=lld`).
- **`8 B/arc` `float32` Compact Mode (`bpath_compact_graph` / `Radix16F32`)**: added `opts.use_compact_f32` and CLI `panel --compact` alongside exact memory-footprint queries (`bpath_bio_graph_csr_bytes`, `bpath_bio_graph_compact_bytes`), reducing CSR graph memory by ~50% with identical FDA panel AUROC and deterministic multi-threaded Monte Carlo permutations.
- **Polypharmacology / Receptor Interactome Voronoi Partitioning (`bpath_bio_voronoi`, CLI `voronoi`)**: partitions the human interactome into disjoint receptor/target influence territories in monotone `-ln(p)` distance order via `bpath_voronoi_compact`.
- **Peripheral Landmarks (`Bi-ALT`) & Zero-Copy Sublinear Pathways (`bpath_bio_landmarks_build`, `bpath_bio_shortest_pathway`, CLI `pathway --landmarks K`)**: added symmetric Goldberg-Harrelson `Bi-ALT` point-to-point signaling search with finite disconnected-component caps, and upgraded `bpath_bio_reconstruct_path` (`len_ko == 0 && len_sources == 1`) to dispatch directly to `bpath_shortest_path_ws` with zero `Edge[]` copy.
- **Menche et al. (*Science* 2015) / Cheng et al. (*Nat. Commun.* 2019) Network Separation (`bpath_bio_separation`, CLI `separation`)**: computes $s_{AB} = \langle d_{AB} \rangle - (\langle d_{AA} \rangle + \langle d_{BB} \rangle)/2$ using sublinear early-stopped (`BPATH_STOP_ANY_TARGET`) leave-one-out intra-module distance queries.
- **Interface-Constrained Pathways via Arc-State Turn Restrictions (`bpath_bio_reconstruct_path_constrained`, CLI `pathway --forbid-triplets` / `--no-backtrack`)**: enforces mutually exclusive 2-hop protein binding-domain triplets (`u -> v -> w`) and immediate backtracking prohibition directly on CSR arcs with zero $O(\sum \deg^2)$ line-graph blowup.
- **Periodic 24-Hour FIFO Circadian / Temporal Signaling (`bpath_bio_temporal_pathway`, CLI `pathway --depart T --circadian`)**: computes exact FIFO-validated (`slope >= -1.0` including periodic wrap-around) time-dependent signaling pathways over raised-cosine or custom piecewise-linear temporal profiles.
- **Expanded Lean 4 Formal Verification (`lean/Bio.lean`)**: added `alt_landmark_admissible`, `menche_separation_symm`, and `fifo_arrival_mono`, bringing the machine-checked real-arithmetic suite to **16 zero-`sorry` theorems**.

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
