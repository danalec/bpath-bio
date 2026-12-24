# `bpath-bio` — Exact Network Medicine, Drug Repurposing & In-Silico Synthetic Lethality Engine

[![CI](https://github.com/danalec/bpath-bio/actions/workflows/ci.yml/badge.svg)](https://github.com/danalec/bpath-bio/actions/workflows/ci.yml)
[![CodeQL](https://github.com/danalec/bpath-bio/actions/workflows/codeql.yml/badge.svg)](https://github.com/danalec/bpath-bio/actions/workflows/codeql.yml)
[![License: AGPL-3.0 + Commercial](https://img.shields.io/badge/License-AGPL--3.0%20%2B%20Commercial-blue.svg)](LICENSE)
[![GitHub Stars](https://img.shields.io/github/stars/danalec/bpath-bio?style=flat&color=yellow)](https://github.com/danalec/bpath-bio/stargazers)

> Pure **C99 + pthreads** computational biology engine powered by **[`danalec/bpath`](https://github.com/danalec/bpath)** ([DOI 10.5281/zenodo.25328477](https://doi.org/10.5281/zenodo.25328477)), featuring runtime **AVX-512 / AVX2 / NEON / SWAR** kernel dispatch, **8 B/arc compact Voronoi & proximity**, **Bi-ALT landmarks & Menche/Cheng module separation**, **arc-state binding-interface turn restrictions**, **24-hour FIFO circadian signaling**, **16 machine-checked Lean 4 theorems** (real-arithmetic model, zero `sorry`), and end-to-end validation on the real **STRING v12 Human Interactome** (16,201 proteins, 473,860 directed arcs).

> [!NOTE]
> **Research software disclaimer.** `bpath-bio` is a computational biology and algorithm-engineering tool (AGPL-3.0 + Commercial). All outputs are *in-silico* network hypotheses for research and benchmarking — **not clinical or medical advice**.

---

## Why `bpath` for Computational Biology & Drug Repurposing?

In human protein–protein interaction (PPI) networks such as **STRING v12**, every edge carries a confidence score $p(e) \in (0, 1)$. Transforming edge weights via $w(e) = -\ln p(e) > 0$ makes shortest paths mathematically identical to **maximum-likelihood signaling pathways** ($\arg\max \prod_{e \in P} p(e)$).

Four bottlenecks break conventional pipelines here:

1. **Continuous IEEE-754 weights & memory bandwidth:** $-\ln p(e)$ is a continuous real number, ruling out integer Dial queues without lossy rounding. `bpath`'s **Base-16 IEEE-754 monotone Radix Heap** (`occ[4]` two-level bitmaps + runtime `CPUID/XGETBV` SIMD kernel dispatch) solves continuous `f64` weights **2.42× faster** single-threaded (`1.478 ms/call` vs. `3.577 ms/call`) than a tuned C99 4-ary heap on real human STRING v12, while `bpath`'s **`8 B/arc` `float32` Compact Mode** (`Radix16F32`) cuts CSR RAM by **49.6%** (`3.86 MB` vs. `7.65 MB`) and runs **2.54× faster** multi-threaded (`12.12 s` vs. `30.76 s`) with identical FDA AUROC (`0.6094`).
2. **Millions of Monte Carlo permutations:** Guney et al.'s (*Nature Communications* 2016) drug–disease closest proximity
   $$d_c(D, T) = \frac{1}{|T|} \sum_{t \in T} \left(d_0(t) + \min_{s \in D} d(t, s)\right)$$
   runs 1,000 degree-preserving permutations per `(drug, disease)` pair. `bpath_bio_proximity` executes each trial as a **single** multi-source `bpath_solve_ws` (or `bpath_solve_compact`) call, parallelized lock-free across CPU cores with bit-identical deterministic SplitMix64 seeding across any thread count.
3. **Dynamic knockouts & mutually exclusive binding interfaces:** Screening resistance bypass routes and pairwise **synthetic lethality** mutates the network on every knockout (`O(deg(u))` in-place weight blocking + `BPATH_FORCE_RADIX16`), while mutually exclusive 2-hop domain interactions (`u -> v -> w`) are enforced directly over CSR arcs via `bpath`'s **arc-state turn solver** with **zero $O(\sum \deg^2)$ line-graph blowup** (critical on hubs like `TP53` with $\deg = 766$).
4. **Sublinear point-to-point & temporal signaling:** Symmetric Goldberg–Harrelson **`Bi-ALT(16)` peripheral landmarks** accelerate point-to-point pathway queries by **15.67×** (`41.3 µs/query`), sublinear early-stopped (`BPATH_STOP_ANY_TARGET`) leave-one-out queries compute Menche/Cheng module separation $s_{AB}$ across all 28 FDA drug pairs in **110.5 ms**, and **periodic FIFO profiles** model 24-hour circadian signaling modulation exactly.

---

## Real STRING v12 Human Interactome Results (Bare-Metal CachyOS)

Measured on **bare-metal CachyOS** (`Linux 7.3.8-1-cachyos`, **AMD Ryzen 7 255**, 10 threads, runtime-detected `avx512` kernel, `gcc 16.2.1 -O3 -flto=auto`, Python 3.14.10) against real **STRING v12 Human PPI** (`TaxID 9606`, `combined_score >= 700`, **16,201 human proteins**, **236,930 undirected edges / 473,860 directed CSR arcs**; full raw JSON with SHA-256 and hardware provenance in [`results/string_v12_results.json`](results/string_v12_results.json) and zero-CDN interactive report in [`results/bpath_bio_report.html`](results/bpath_bio_report.html)):

### 1. Throughput: 64,064 Multi-Source Runs (8×8 FDA Panel × 1,000 Permutations)

| Engine | Threads | CSR Footprint | Time / multi-source call | Full 64,064-run panel | Speedup vs. Python `heapq` | Speedup vs. C99 4-ary Heap |
|---|---:|---:|---:|---:|---:|---:|
| Pure-Python `heapq` Dijkstra | 1 | — | 125.10 ms | ~8,014 s *(2.23 h projected)* | 1.0× | — |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 1 | 7.65 MB | 3.577 ms | ~229.1 s | 35.0× | 1.00× |
| `bpath-bio` `8 B/arc` Compact `f32` (`--compact`) | 1 | **3.86 MB** *(−49.6%)* | 1.604 ms | ~102.8 s | 78.0× | 2.23× |
| **`bpath-bio` Adaptive `f64` (`avx512`)** | **1** | 7.65 MB | **1.478 ms** | ~94.7 s | **84.7×** | **2.42×** |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 10 | 7.65 MB | 0.480 ms *(eff.)* | 30.76 s | 260.5× | 1.00× |
| **`bpath-bio` Adaptive `f64` (`avx512`)** | **10** | 7.65 MB | **0.215 ms *(eff.)*** | **13.76 s** | **582.3×** | **2.23×** |
| **`bpath-bio` `8 B/arc` Compact `f32` (`--compact`)** | **10** | **3.86 MB** *(−49.6%)* | **0.189 ms *(eff.)*** | **12.12 s** | **661.3×** | **2.54×** |

### 2. Zero-Leakage Biological Validation (8×8 FDA Panel, Exact Guney `d_c`)

To eliminate target/disease label leakage, **all 20 drug target genes are strictly excluded from all 8 disease modules** (`|T_i ∩ D_j| = 0` across all 64 pairs, asserted programmatically in [`tools/bench_bio.py`](tools/bench_bio.py)), so every score reflects genuine multi-hop network proximity rather than trivial $d = 0$ self-overlap:

| Interactome Variant | Proteins | Undirected Edges | AUROC (95% bootstrap CI) | Known Median $Z$ | Off-Indication Median $Z$ |
|---|---:|---:|---:|---:|---:|
| STRING v12 `combined_score >= 700` (`f64` & `--compact` `f32`) | 16,201 | 236,930 | **0.6094** `[0.391, 0.826]` | `+0.06` | `-0.02` |
| **STRING v12 `experimental + database >= 700` (zero text-mining)** | **11,551** | **112,845** | **0.6629** `[0.442, 0.857]` | **`-0.30`** | **`-0.09`** |

- **Empirical significance & edge-weight floor behavior:** Under `combined_score >= 700`, `Vemurafenib+Trametinib → BRAF-Mutant Melanoma` ($p = 0.0010$, $Z = -1.19$) and `Ruxolitinib → Myelofibrosis / JAK-STAT` ($p = 0.0020$, $Z = -1.34$) reach the exact minimum possible 1-hop non-zero distance ($d_c = -\ln(0.999) \approx 0.0010$), yet parametric Z-scores are compressed by the right-skewed null tail of high-degree STRING hubs. Removing literature text-mining (`--channels experimental,database`) eliminates spurious co-mention shortcuts and **improves** zero-overlap AUROC from `0.6094` to `0.6629` (computed in `7.00 s` on 10 threads).
- **Sample-size caveat:** With $n = 8$ known indications vs. 56 off-indication pairs, this curated 8×8 panel is a reproducible methodological and throughput benchmark (hence the wide 95% bootstrap CIs), not a powered clinical validation. For high-power studies, run `bpath_bio_cli panel` on full DrugBank × OMIM/DisGeNET cohorts.

### 3. Bit-Identical Parallel Brandes Betweenness Across All 16,201 Human Proteins

Powered directly by `bpath_query_sparse_ws` monotone settled output with fixed-tile deterministic reduction (bit-identical across 1, 2, 4, 10, or any thread count; confidence cutoff $\tau = 0.50$, **11.74 seconds** for all 16,201 human proteins on 10 threads; 512 unbounded stratified sources in **436 ms**):

| Rank | Protein | Degree | Betweenness ($\tau = 0.50$) | Biological Role |
|---:|---|---:|---:|---|
| 1 | `TP53` | 766 | 25,388,620.4 | Tumor suppressor ("Guardian of the Genome") |
| 2 | `SRC` | 407 | 23,471,971.6 | Non-receptor tyrosine kinase / proto-oncogene |
| 3 | `CTNNB1` | 465 | 20,042,576.8 | Beta-catenin (Wnt signaling hub) |
| 4 | `HSP90AA1` | 360 | 19,776,760.5 | Molecular chaperone |
| 5 | `MDM2` | 192 | 15,230,537.4 | Primary E3 ubiquitin ligase regulating `TP53` |

### 4. Dynamic Perturbation, Escape Pathways & Synthetic Lethality

- **DNA Damage Repair panel (120 pairwise dual knockouts in 78.5 ms):** top synergistic pair discovered unsupervised is **`XRCC5 + XRCC6`** (the Ku80/Ku70 NHEJ DNA double-strand break repair heterodimer); knocking out `TP53` on `ATM → TP53 → RAD51` uncovers the bypass route **`MRE11 → BARD1 → RAD51`**.
- **MAPK / RTK panel (153 pairwise dual knockouts in 96.9 ms):** top synergistic pair **`MAP2K1 + SRC`**; knocking out `HSP90AA1` on `ERBB2 → HSP90AA1 → TP53 → MAPK1` uncovers the escape path **`IGF1R → ESR1 → JUN → MAPK1`**.

### 5. Interactome Voronoi Territories, Drug–Drug Separation & Constrained / Circadian Pathways

- **`8 B/arc` Compact Receptor Voronoi Partitioning (`bpath_bio_voronoi` / CLI `voronoi`):** partitions **15,789 human proteins** ($\tau = 0.50$) into 6 disjoint RTK/DDR receptor influence territories (`ATM`: 6,815; `ERBB2`: 3,115; `EGFR`: 2,743; `IGF1R`: 1,677; `MET`: 1,063; `ATR`: 376) in **2.74 ms**.
- **Menche et al. (*Science* 2015) / Cheng et al. (*Nat. Commun.* 2019) Network Separation (`bpath_bio_separation` / CLI `separation`):** computes $s_{AB} = \langle d_{AB} \rangle - (\langle d_{AA} \rangle + \langle d_{BB} \rangle)/2$ across all **28 FDA drug pairs in 110.53 ms** using sublinear early-stopped (`BPATH_STOP_ANY_TARGET`) leave-one-out intra-module distances, contrasting adjacent kinase inhibitors (`Lapatinib + Ruxolitinib`, $s_{AB} = +0.0020$) against widely separated cross-pathway drugs (`Imatinib + Sildenafil`, $s_{AB} = +0.1059$).
- **Peripheral Landmarks `Bi-ALT(16)` (`bpath_bio_landmarks_build` + `bpath_bio_shortest_pathway`):** solves `TLR4 → BRCA2` in **0.0413 ms/query** vs. `0.6473 ms` sublinear unidirectional (**15.67× speedup**; 16-landmark precomputation `86.6 ms`).
- **Arc-State Binding-Interface Turn Restrictions (`bpath_bio_reconstruct_path_constrained`):** forbidding the mutually exclusive 2-hop binding transition `EGFR:HSP90AA1:TP53` + immediate backtracking reroutes `EGFR → HSP90AA1 → TP53 → BRCA1 → MYC` to **`EGFR → SRC → ESR1 → BRCA1 → MYC`** in **0.335 ms** with zero $O(\sum \deg^2)$ line-graph blowup.
- **Periodic 24-Hour FIFO Circadian Signaling (`bpath_bio_temporal_pathway`):** modulating `HSP90AA1:12:2.5` (peak expression at 12h) switches optimal `EGFR → MYC` signaling between **`EGFR → SRC → ESR1 → BRCA1 → MYC`** during circadian trough repression (`t = 0h`) and **`EGFR → HSP90AA1 → TP53 → BRCA1 → MYC`** at acrophase peak expression (`t = 12h`).

---

## Formal Verification in Lean 4 ([`lean/Bio.lean`](lean/Bio.lean))

Sixteen machine-checked theorems over `ℝ` ([`lean/Check.lean`](lean/Check.lean), zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only):

- `negLog_nonneg`, `negLog_mul_eq_add`, `negLog_antitone` — non-negativity, additivity, and order reversal of $-\ln p$.
- `pathProb_pos`, `pathWeight_eq_negLog_pathProb` — exact equivalence between minimum additive path weight and maximum-likelihood pathway probability $\prod p_i$.
- `confidence_cutoff_iff` — proves budget $B = -\ln\tau$ retains **all and only** pathways with joint confidence $\ge \tau$.
- `knockout_pathWeight_mono`, `knockout_minWeight_mono` — proves in-silico knockouts never decrease the cost of any pathway or the **minimum** signaling cost over any finite family of candidate pathways ($\Delta(u) \ge 0$).
- `guney_proximity_exact`, `guney_undirected_symm`, `affinity_proximity_exact` — proves single-call multi-source distance vectors compute exact Guney et al. (2016) target-averaged proximity (with undirected seeding symmetry) and disease-centric affinity-weighted proximity.
- `brandes_dag_strict_order`, `brandes_dag_acyclic` — proves strict ordering ($d(u) < d(w)$) for any tight edge with $p \in (0, 1)$ and full acyclicity across arbitrary nonempty tight walks (enforced in C by rejecting $p = 1.0$ zero-weight graphs in `bpath_bio_betweenness`).
- `alt_landmark_admissible` — proves bidirectional Goldberg–Harrelson ALT landmark lower bounds $\max(d(L, t) - d(L, u),\, d(u, L) - d(t, L)) \le d(u, t)$ never overestimate shortest-path distance under directed triangle inequalities.
- `menche_separation_symm` — proves exact symmetry $s_{AB} = s_{BA}$ of Menche et al. (2015) / Cheng et al. (2019) network separation.
- `fifo_arrival_mono` — proves FIFO non-overtaking arrival monotonicity ($t_1 + w(t_1) \le t_2 + w(t_2)$) whenever temporal signaling modulation satisfies slope $\ge -1$.

> [!NOTE]
> **Verification scope:** The Lean 4 proofs formalize the real-number (`ℝ`) mathematical contracts of the algorithms. The C99/IEEE-754 implementation is verified separately by 11 unit & randomized Floyd–Warshall / reference-Brandes oracle property test suites, Clang ASan+UBSan, `clang-tidy`, CodeQL, and libFuzzer.

---

## Quick Start & Reproduction

Requires a POSIX C99 toolchain (`gcc` or `clang`, `pthreads`, CMake ≥ 3.16).

```bash
# 1. Build Release (Fat LTO) + run all 11 C99 unit & randomized oracle test suites
cmake -S . -B build/release -G Ninja -DCMAKE_BUILD_TYPE=Release -DBPATH_BIO_WERROR=ON
cmake --build build/release -j
ctest --test-dir build/release --output-on-failure -V

# 2. Fetch real STRING v12 Human PPI (CC-BY-4.0, SHA-256 verified)
python3 tools/fetch_string.py --min-score 700
python3 tools/fetch_string.py --min-score 700 --channels experimental,database

# 3. Explore CLI subcommands (8 B/arc compact, Voronoi, separation, Bi-ALT, turns, circadian)
./build/release/bpath_bio_cli voronoi data/string_v12/human_string_v12_s700.bin \
  --seeds EGFR,ERBB2,MET,IGF1R,ATM,ATR --min-conf 0.50
./build/release/bpath_bio_cli separation data/string_v12/human_string_v12_s700.bin \
  --mod-a ABL1,KIT,PDGFRA --mod-b PDE5A
./build/release/bpath_bio_cli pathway data/string_v12/human_string_v12_s700.bin \
  TLR4 BRCA2 --landmarks 16 --repeats 100
./build/release/bpath_bio_cli pathway data/string_v12/human_string_v12_s700.bin \
  EGFR MYC --forbid-triplets EGFR:HSP90AA1:TP53 --no-backtrack
./build/release/bpath_bio_cli pathway data/string_v12/human_string_v12_s700.bin \
  EGFR MYC --depart 0 --circadian HSP90AA1:12:2.5

# 4. Run full bare-metal benchmark suite & render zero-CDN HTML report
python3 tools/bench_bio.py
python3 tools/render_report.py

# 5. Run Clang libFuzzer smoke check on the BPBIO001 binary parser
cmake -S . -B build/fuzz -G Ninja -DCMAKE_C_COMPILER=clang \
  -DBPATH_BIO_BUILD_FUZZER=ON -DBPATH_BIO_BUILD_TESTS=OFF
cmake --build build/fuzz -j --target fuzz_load_bin
mkdir -p build/fuzz-corpus && cp fuzz/corpus/* build/fuzz-corpus/
./build/fuzz/fuzz_load_bin build/fuzz-corpus -max_total_time=10

# 6. Verify Lean 4 formal proofs (16 theorems, zero sorry, standard axioms)
cd lean && lake exe cache get && lake build && lake env lean Check.lean
```

## License & Citation

Dual-licensed under **GNU AGPL-3.0-only** ([`LICENSE`](LICENSE)) for open-source use, or a **commercial license** for closed-source / proprietary / SaaS deployments (contact `danalec@gmail.com`). Built on [`danalec/bpath`](https://github.com/danalec/bpath). Citation metadata is provided in [`CITATION.cff`](CITATION.cff).

## Star History

<a href="https://star-history.com/#danalec/bpath-bio&Date">
<picture>
<source media="(prefers-color-scheme: dark)" srcset="https://api.star-history.com/svg?repos=danalec/bpath-bio&type=Date&theme=dark">
<source media="(prefers-color-scheme: light)" srcset="https://api.star-history.com/svg?repos=danalec/bpath-bio&type=Date">
<img alt="Star History Chart" src="https://api.star-history.com/svg?repos=danalec/bpath-bio&type=Date">
</picture>
</a>
