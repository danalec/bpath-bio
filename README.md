# `bpath-bio` — Exact Network Medicine, Drug Repurposing & In-Silico Synthetic Lethality Engine

> Pure **C99 + pthreads** computational biology engine powered by **[`danalec/bpath`](https://github.com/danalec/bpath)** ([DOI 10.5281/zenodo.25328477](https://doi.org/10.5281/zenodo.25328477)), with **13 machine-checked Lean 4 theorems** (real-arithmetic model, zero `sorry`) and end-to-end validation on the real **STRING v12 Human Interactome** (16,201 proteins, 473,860 directed arcs).

> [!NOTE]
> **Research software disclaimer.** `bpath-bio` is an open-source computational biology and algorithm-engineering tool (Apache-2.0). All outputs are *in-silico* network hypotheses for research and benchmarking — **not clinical or medical advice**.

---

## Why `bpath` for Computational Biology & Drug Repurposing?

In human protein–protein interaction (PPI) networks such as **STRING v12**, every edge carries a confidence score $p(e) \in (0, 1)$. Transforming edge weights via $w(e) = -\ln p(e) > 0$ makes shortest paths mathematically identical to **maximum-likelihood signaling pathways** ($\arg\max \prod_{e \in P} p(e)$).

Three bottlenecks break conventional pipelines here:

1. **Continuous IEEE-754 weights:** $-\ln p(e)$ is a continuous real number, ruling out integer Dial queues without lossy rounding. `bpath`'s exact **Base-16 IEEE-754 monotone Radix Heap** + two-level-bitmap ring handles continuous weights bit-exactly — **1.65× faster** single-threaded and **2.20× faster** multi-threaded than a tuned C99 4-ary heap on real human STRING v12.
2. **Millions of Monte Carlo permutations:** Guney et al.'s (*Nature Communications* 2016) drug–disease closest proximity
   $$d_c(D, T) = \frac{1}{|T|} \sum_{t \in T} \left(d_0(t) + \min_{s \in D} d(t, s)\right)$$
   runs 1,000 degree-preserving permutations per `(drug, disease)` pair. `bpath_bio_proximity` executes each trial as a **single** multi-source `bpath_solve_ws` call (supporting both exact Guney target-averaged `BPATH_BIO_DC_GUNEY` — default — and disease-centric `BPATH_BIO_DC_DISEASE_CENTRIC`, on undirected and directed graphs, with optional signed binding-affinity potentials $d_0(t)$), parallelized lock-free across CPU cores (`1 bpath_workspace` per pthread) with bit-identical deterministic SplitMix64 seeding across any thread count.
3. **Dynamic knockouts break static distance matrices:** Screening resistance bypass routes and pairwise **synthetic lethality** mutates the network on every knockout. `bpath-bio` blocks and restores incident arcs in $O(\deg(u))$ per thread using reverse CSR indices + `BPATH_FORCE_RADIX16` — zero $O(m)$ graph rebuilds, zero preprocessing.

---

## Real STRING v12 Human Interactome Results (Bare-Metal Linux)

Measured on **bare-metal CachyOS** (`Linux 7.3.8-1-cachyos`, **AMD Ryzen 7 255**, 10 threads, `gcc 16.2.1 -O3`, Python 3.14.10) against real **STRING v12 Human PPI** (`TaxID 9606`, `combined_score >= 700`, **16,201 human proteins**, **236,930 undirected edges / 473,860 directed CSR arcs**; full raw JSON with SHA-256 and hardware provenance in [`results/string_v12_results.json`](results/string_v12_results.json) and zero-CDN interactive report in [`results/bpath_bio_report.html`](results/bpath_bio_report.html)):

### 1. Throughput: 64,064 Multi-Source Runs (8×8 FDA Panel × 1,000 Permutations)

| Engine | Threads | Time / multi-source call | Full 64,064-run panel | Speedup vs. Python `heapq` | Speedup vs. C99 4-ary Heap |
|---|---:|---:|---:|---:|---:|
| Pure-Python `heapq` Dijkstra | 1 | 194.93 ms | ~12,488 s *(3.47 h projected)* | 1.0× | — |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 1 | 3.247 ms | ~208.0 s | 60.0× | 1.00× |
| **`bpath-bio` (adaptive `bpath`)** | **1** | **1.971 ms** | ~126.3 s | **98.9×** | **1.65×** |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 10 | 0.494 ms *(eff.)* | 31.67 s | 394.3× | 1.00× |
| **`bpath-bio` (adaptive `bpath`)** | **10** | **0.225 ms *(eff.)*** | **14.42 s** | **866.1×** | **2.20×** |

### 2. Zero-Leakage Biological Validation (8×8 FDA Panel, Exact Guney `d_c`)

To eliminate target/disease label leakage, **all 20 drug target genes are strictly excluded from all 8 disease modules** (`|T_i ∩ D_j| = 0` across all 64 pairs, asserted programmatically in [`tools/bench_bio.py`](tools/bench_bio.py)), so every score reflects genuine multi-hop network proximity rather than trivial $d = 0$ self-overlap:

| Interactome Variant | Proteins | Undirected Edges | AUROC (95% bootstrap CI) | Known Median $Z$ | Off-Indication Median $Z$ |
|---|---:|---:|---:|---:|---:|
| STRING v12 `combined_score >= 700` | 16,201 | 236,930 | **0.609** `[0.391, 0.826]` | `+0.06` | `-0.02` |
| **STRING v12 `experimental + database >= 700` (zero text-mining)** | **11,551** | **112,845** | **0.663** `[0.442, 0.857]` | **`-0.30`** | **`-0.09`** |

- **Empirical significance & edge-weight floor behavior:** Under `combined_score >= 700`, `Vemurafenib+Trametinib → BRAF-Mutant Melanoma` ($p = 0.0010$, $Z = -1.19$) and `Ruxolitinib → Myelofibrosis / JAK-STAT` ($p = 0.0020$, $Z = -1.34$) reach the exact minimum possible 1-hop non-zero distance ($d_c = -\ln(0.999) \approx 0.0010$), yet parametric Z-scores are compressed by the right-skewed null tail of high-degree STRING hubs. Removing literature text-mining (`--channels experimental,database`) eliminates spurious co-mention shortcuts and **improves** zero-overlap AUROC from `0.609` to `0.663`.
- **Sample-size caveat:** With $n = 8$ known indications vs. 56 off-indication pairs, this curated 8×8 panel is a reproducible methodological and throughput benchmark (hence the wide 95% bootstrap CIs), not a powered clinical validation. For high-power studies, run `bpath_bio_cli panel` on full DrugBank × OMIM/DisGeNET cohorts.

### 3. Bit-Identical Parallel Brandes Betweenness Across All 16,201 Human Proteins

Powered directly by `bpath_query_sparse_ws` monotone settled output with fixed-tile deterministic reduction (bit-identical across 1, 2, 4, 10, or any thread count; confidence cutoff $\tau = 0.50$, **12.95 seconds** for all 16,201 human proteins on 10 threads; 512 unbounded stratified sources in **431 ms**):

| Rank | Protein | Degree | Betweenness ($\tau = 0.50$) | Biological Role |
|---:|---|---:|---:|---|
| 1 | `TP53` | 766 | 25,388,620.4 | Tumor suppressor ("Guardian of the Genome") |
| 2 | `SRC` | 407 | 23,471,971.6 | Non-receptor tyrosine kinase / proto-oncogene |
| 3 | `CTNNB1` | 465 | 20,042,576.8 | Beta-catenin (Wnt signaling hub) |
| 4 | `HSP90AA1` | 360 | 19,776,760.5 | Molecular chaperone |
| 5 | `MDM2` | 192 | 15,230,537.4 | Primary E3 ubiquitin ligase regulating `TP53` |

### 4. Dynamic Perturbation, Escape Pathways & Synthetic Lethality

- **DNA Damage Repair panel (120 pairwise dual knockouts in 107.0 ms):** top synergistic pair discovered unsupervised is **`XRCC5 + XRCC6`** (the Ku80/Ku70 NHEJ DNA double-strand break repair heterodimer); knocking out `BARD1` on `MRE11 → BARD1 → RAD51` uncovers the bypass route **`ATM → BRCA1 → RAD51`**.
- **MAPK / RTK panel (153 pairwise dual knockouts in 128.4 ms):** top synergistic pair **`MAP2K1 + SRC`**; knocking out `ESR1` on `IGF1R → ESR1 → JUN → MAPK1` uncovers the escape path **`EGFR → HSP90AA1 → TP53 → MAPK1`**.

---

## Formal Verification in Lean 4 ([`lean/Bio.lean`](lean/Bio.lean))

Thirteen machine-checked theorems over `ℝ` (`lean/Check.lean`, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only):

- `negLog_nonneg`, `negLog_mul_eq_add`, `negLog_antitone` — non-negativity, additivity, and order reversal of $-\ln p$.
- `pathProb_pos`, `pathWeight_eq_negLog_pathProb` — exact equivalence between minimum additive path weight and maximum-likelihood pathway probability $\prod p_i$.
- `confidence_cutoff_iff` — proves budget $B = -\ln\tau$ retains **all and only** pathways with joint confidence $\ge \tau$.
- `knockout_pathWeight_mono`, `knockout_minWeight_mono` — proves in-silico knockouts never decrease the cost of any pathway or the **minimum** signaling cost over any finite family of candidate pathways ($\Delta(u) \ge 0$).
- `guney_proximity_exact`, `guney_undirected_symm`, `affinity_proximity_exact` — proves single-call multi-source distance vectors compute exact Guney et al. (2016) target-averaged proximity (with undirected seeding symmetry) and disease-centric affinity-weighted proximity.
- `brandes_dag_strict_order`, `brandes_dag_acyclic` — proves strict ordering ($d(u) < d(w)$) for any tight edge with $p \in (0, 1)$ and full acyclicity across arbitrary nonempty tight walks (enforced in C by rejecting $p = 1.0$ zero-weight graphs in `bpath_bio_betweenness`).

> [!NOTE]
> **Verification scope:** The Lean 4 proofs formalize the real-number (`ℝ`) mathematical contracts of the algorithms. The C99/IEEE-754 implementation is verified separately by unit tests, randomized Floyd-Warshall / reference-Brandes oracle property tests, Clang ASan+UBSan, `clang-tidy`, CodeQL, and libFuzzer.

---

## Quick Start & Reproduction

Requires a POSIX C99 toolchain (`gcc` or `clang`, `pthreads`, CMake ≥ 3.16).

```bash
# 1. Build Release + run C99 unit, determinism & randomized oracle property tests
cmake -S . -B build/release -G Ninja -DCMAKE_BUILD_TYPE=Release -DBPATH_BIO_WERROR=ON
cmake --build build/release -j
ctest --test-dir build/release --output-on-failure -V

# 2. Fetch real STRING v12 Human PPI (CC-BY-4.0, SHA-256 verified)
python3 tools/fetch_string.py --min-score 700
# Optional text-mining-free physical + pathway interactome:
python3 tools/fetch_string.py --min-score 700 --channels experimental,database

# 3. Run full bare-metal benchmark suite & render zero-CDN HTML report
python3 tools/bench_bio.py
python3 tools/render_report.py

# 4. Run Clang libFuzzer smoke check on the BPBIO001 binary parser
cmake -S . -B build/fuzz -G Ninja -DCMAKE_C_COMPILER=clang \
  -DBPATH_BIO_BUILD_FUZZER=ON -DBPATH_BIO_BUILD_TESTS=OFF
cmake --build build/fuzz -j --target fuzz_load_bin
mkdir -p build/fuzz-corpus && cp fuzz/corpus/* build/fuzz-corpus/
./build/fuzz/fuzz_load_bin build/fuzz-corpus -max_total_time=10

# 5. Verify Lean 4 formal proofs (13 theorems, zero sorry, standard axioms)
cd lean && lake exe cache get && lake build && lake env lean Check.lean
```

## License & Citation

Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)). Built on [`danalec/bpath`](https://github.com/danalec/bpath). Citation metadata is provided in [`CITATION.cff`](CITATION.cff).
