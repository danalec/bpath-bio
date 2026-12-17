# `bpath-bio` — Exact Network Medicine, Drug Repurposing & In-Silico Synthetic Lethality Engine

> Pure **C99 + pthreads** computational biology engine powered by **[`danalec/bpath`](https://github.com/danalec/bpath)** ([DOI 10.5281/zenodo.25328477](https://doi.org/10.5281/zenodo.25328477)), with **9 machine-checked Lean 4 theorems** (zero `sorry`) and end-to-end validation on the real **STRING v12 Human Interactome** (16,201 proteins, 473,860 directed arcs).

> [!NOTE]
> **Research software disclaimer.** `bpath-bio` is an open-source computational biology and algorithm-engineering tool (Apache-2.0). All outputs are *in-silico* network hypotheses for research and benchmarking — **not clinical or medical advice**.

---

## Why `bpath` for Computational Biology & Drug Repurposing?

In human protein–protein interaction (PPI) networks such as **STRING v12**, every edge carries an interaction probability $p(e) \in (0, 1]$. Transforming edge weights via $w(e) = -\ln p(e) \ge 0$ makes shortest paths mathematically identical to **maximum-likelihood signaling pathways** ($\arg\max \prod_{e \in P} p(e)$).

Three bottlenecks break conventional pipelines here:

1. **Continuous IEEE-754 weights:** $-\ln p(e)$ is a continuous real number, ruling out integer Dial queues without lossy rounding. `bpath`'s exact **Base-16 IEEE-754 monotone Radix Heap** + two-level-bitmap ring handles continuous weights bit-exactly — **1.90× faster** than a tuned C99 4-ary heap on real human STRING v12.
2. **Millions of Monte Carlo permutations:** Guney et al.'s (*Nature Communications* 2016) drug–disease proximity Z-score runs 1,000 degree-preserving permutations per `(drug, disease)` pair. `bpath_bio_proximity` executes each trial as a **single** multi-source `bpath_solve_ws` call (supporting optional **signed** binding-affinity seed potentials $d_0(t)$), parallelized lock-free across CPU cores (`1 bpath_workspace` per pthread) with bit-identical deterministic SplitMix64 seeding across any thread count.
3. **Dynamic knockouts break static distance matrices:** Screening resistance bypass routes and pairwise **synthetic lethality** mutates the network on every knockout. `bpath-bio` blocks and restores incident arcs in $O(\deg(u))$ per thread using reverse CSR indices + `BPATH_FORCE_RADIX16` — zero $O(m)$ graph rebuilds, zero preprocessing.

---

## Real STRING v12 Human Interactome Results

Measured on real **STRING v12 Human PPI** (`TaxID 9606`, `combined_score >= 700`, **16,201 human proteins**, **236,930 undirected edges / 473,860 directed CSR arcs**; `gcc 14.3 -O3`, 16 threads; full raw JSON in [`results/string_v12_results.json`](results/string_v12_results.json) and zero-CDN interactive report in [`results/bpath_bio_report.html`](results/bpath_bio_report.html)):

### 1. Throughput: 64,064 Multi-Source Runs (8×8 FDA Panel × 1,000 Permutations)

| Engine | Threads | Time / multi-source call | Full 64,064-run panel | Speedup vs. Python `heapq` | Speedup vs. C99 4-ary Heap |
|---|---:|---:|---:|---:|---:|
| Pure-Python `heapq` Dijkstra | 1 | 99.29 ms | ~6,361 s *(1.77 h projected)* | 1.0× | — |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 1 | 2.563 ms | ~164.2 s | 38.7× | 1.00× |
| **`bpath-bio` (adaptive `bpath`)** | **1** | **1.346 ms** | ~86.2 s | **73.8×** | **1.90×** |
| C99 4-ary Heap (`BPATH_FORCE_HEAP`) | 16 | 0.234 ms *(eff.)* | 14.99 s | 424.3× | 1.00× |
| **`bpath-bio` (adaptive `bpath`)** | **16** | **0.136 ms *(eff.)*** | **8.71 s** | **730.3×** | **1.72×** |

### 2. Biological Validation (8×8 FDA Drug–Disease Matrix)

- **AUROC:** **`0.788`** separating the 8 clinically approved FDA drug–disease pairs from 56 off-indication pairs (`median known Z = -1.57` vs. `median off-indication Z = -0.31`).
- **Top known FDA indications recovered at $p \le 0.003$:**
  - `Lapatinib → HER2+ Breast Cancer`: $Z = -2.49$, $p = 0.0010$
  - `Vemurafenib+Trametinib → BRAF-Mutant Melanoma`: $Z = -1.81$, $p = 0.0010$
  - `Imatinib → Chronic Myeloid Leukemia`: $Z = -1.77$, $p = 0.0010$
  - `Ruxolitinib → Myelofibrosis / JAK-STAT`: $Z = -1.76$, $p = 0.0010$
  - `Olaparib → BRCA-Deficient Ovarian/Breast`: $Z = -1.57$, $p = 0.0030$
- **Top unsupervised off-diagonal repurposing signals ($Z \le -2.0$):**
  - **`Metformin → HER2+ Breast Cancer`** ($Z = -2.06$, $p = 0.0020$) — clinically studied AMPK/mTOR axis in HER2+ breast cancer.
  - **`Imatinib → HER2+ Breast Cancer`** ($Z = -2.30$, $p = 0.0020$) — shared RTK/SRC/PI3K signaling module.

### 3. Exact Parallel Brandes Betweenness Across All 16,201 Human Proteins

Powered directly by `bpath_query_sparse_ws` monotone settled output (no custom priority queue, confidence cutoff $\tau = 0.50$, **6.45 seconds** for all 16,201 human proteins on 16 threads):

| Rank | Protein | Degree | Betweenness ($\tau = 0.50$) | Biological Role |
|---:|---|---:|---:|---|
| 1 | `TP53` | 766 | 25,388,620 | Tumor suppressor ("Guardian of the Genome") |
| 2 | `SRC` | 407 | 23,471,972 | Non-receptor tyrosine kinase / proto-oncogene |
| 3 | `CTNNB1` | 465 | 20,042,577 | Beta-catenin (Wnt signaling hub) |
| 4 | `HSP90AA1` | 360 | 19,776,761 | Molecular chaperone |
| 5 | `MDM2` | 192 | 15,230,537 | Primary E3 ubiquitin ligase regulating `TP53` |

### 4. Dynamic Perturbation, Escape Pathways & Synthetic Lethality

- **DNA Damage Repair panel (120 pairwise dual knockouts in 45.7 ms):** top synergistic pair discovered unsupervised is **`XRCC5 + XRCC6`** (the Ku80/Ku70 NHEJ DNA double-strand break repair heterodimer); knocking out `BARD1` on `MRE11 → BARD1 → RAD51` automatically uncovers the exact bypass route **`ATM → BRCA1 → RAD51`**.
- **MAPK / RTK panel (153 pairwise dual knockouts in 59.2 ms):** top synergistic pair **`MAP2K1 + SRC`**; knocking out `ESR1` on `IGF1R → ESR1 → JUN → MAPK1` uncovers the escape path **`EGFR → HSP90AA1 → TP53 → MAPK1`**.

---

## Formal Verification in Lean 4 ([`lean/Bio.lean`](lean/Bio.lean))

Nine machine-checked theorems (`lean/Check.lean`, zero `sorry`, standard axioms only):

- `negLog_nonneg`, `negLog_mul_eq_add`, `negLog_antitone` — non-negativity, additivity, and order reversal of $-\ln p$.
- `pathProb_pos`, `pathWeight_eq_negLog_pathProb` — exact equivalence between minimum additive path weight and maximum-likelihood pathway probability $\prod p_i$.
- `confidence_cutoff_iff` — proves `bpath_query_sparse_ws` with budget $B = -\ln\tau$ retains **all and only** pathways with joint confidence $\ge \tau$.
- `knockout_pathWeight_mono` — proves in-silico knockouts never decrease optimal signaling cost ($\Delta(u) \ge 0$).
- `affinity_proximity_exact` — proves single-call `bpath_solve_ws` computes exact affinity-weighted Guney proximity $d_c(T, D)$.
- `brandes_dag_strict_order` — proves strict DAG acyclicity ($d(u) < d(w)$) for any tight edge with $p < 1$ (as in STRING v12 where $p \le 0.999$) under `bpath_query_sparse_ws`'s monotone settled sequence.

---

## Quick Start & Reproduction

```bash
# 1. Build Release + run C99 unit/determinism/Brandes/SL tests
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DBPATH_BIO_WERROR=ON
cmake --build build/release -j
ctest --test-dir build/release --output-on-failure

# 2. Fetch real STRING v12 Human PPI (CC-BY-4.0) & run full benchmark + HTML report
python3 tools/fetch_string.py --min-score 700
python3 tools/bench_bio.py
python3 tools/render_report.py

# 3. Verify Lean 4 formal proofs (zero sorry, standard axioms)
cd lean && lake exe cache get && lake build && lake env lean Check.lean
```

## License

Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)). Built on [`danalec/bpath`](https://github.com/danalec/bpath).
