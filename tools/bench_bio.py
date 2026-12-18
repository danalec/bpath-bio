#!/usr/bin/env python3
"""Run end-to-end real STRING v12 Human PPI experiments & benchmarks for bpath-bio.

Measures:
  1. 8x8 FDA Drug-Disease Network Proximity (64 pairs x 1,000 degree-preserving
     permutations = 64,064 multi-source runs) using exact Guney et al. (2016)
     target-averaged proximity d_c(D, T) with STRICT ZERO target/disease gene
     overlap (|T_i intersect D_j| = 0 across all 64 pairs):
     - Mann-Whitney AUROC + 10,000-resample stratified bootstrap 95% CI
     - Diagonal vs. off-diagonal Z-scores
     - Wall-clock speedup (bpath MT vs bpath 1T vs 4-ary heap 1T/MT vs pure-Python heapq)
     - Optional text-mining-free sensitivity check on experimental+database channels
  2. Dynamic In-Silico Perturbation, Bypass/Escape Pathways & Pairwise Synthetic
     Lethality on two real oncology signaling panels (MAPK/RTK & DNA Repair).
  3. Exact Deterministic Parallel Brandes Betweenness Centrality powered by
     bpath_query_sparse_ws.

Writes canonical JSON results with full hardware, compiler, and provenance
metadata to results/string_v12_results.json.
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import math
import os
import pathlib
import platform
import random
import struct
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
CLI = ROOT / "build" / "release" / "bpath_bio_cli"
PANEL_JSON = ROOT / "data" / "fda_panel.json"
DEFAULT_BIN = ROOT / "data" / "string_v12" / "human_string_v12_s700.bin"
DEFAULT_EXPDB_BIN = ROOT / "data" / "string_v12" / "human_string_v12_experimental_database_s700.bin"
OUT_JSON = ROOT / "results" / "string_v12_results.json"


def compute_auroc(pos: list[float], neg: list[float]) -> float:
    """Exact Mann-Whitney AUROC for (higher_is_better_scores)."""
    if not pos or not neg:
        return 0.0
    wins = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                wins += 1.0
            elif p == n:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def bootstrap_auroc_ci(
    pos: list[float], neg: list[float], n_boot: int = 10000, seed: int = 20261217
) -> tuple[float, float]:
    """Stratified percentile bootstrap 95% confidence interval for AUROC."""
    rng = random.Random(seed)
    np_len, nn_len = len(pos), len(neg)
    vals: list[float] = []
    for _ in range(n_boot):
        bp = [pos[rng.randrange(np_len)] for _ in range(np_len)]
        bn = [neg[rng.randrange(nn_len)] for _ in range(nn_len)]
        vals.append(compute_auroc(bp, bn))
    vals.sort()
    lo = vals[int(0.025 * n_boot)]
    hi = vals[int(0.975 * n_boot)]
    return round(lo, 4), round(hi, 4)


def assert_zero_leakage(panel: dict) -> int:
    """Verify strict zero overlap between all drug targets and all disease modules."""
    max_ov = 0
    for drug in panel["drugs"]:
        tset = set(drug["targets"])
        for dis in panel["diseases"]:
            ov = tset & set(dis["genes"])
            if ov:
                raise SystemExit(
                    f"Label leakage detected: drug '{drug['name']}' and disease "
                    f"'{dis['name']}' share genes {sorted(ov)}"
                )
            max_ov = max(max_ov, len(ov))
    return max_ov


def detect_hardware_provenance(cli_path: pathlib.Path) -> dict:
    """Collect OS, kernel, CPU model, compiler, and git provenance metadata."""
    os_name = platform.platform()
    os_release = pathlib.Path("/etc/os-release")
    if os_release.exists():
        for line in os_release.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("PRETTY_NAME="):
                os_name = line.split("=", 1)[1].strip().strip('"')
                break

    cpu_model = platform.processor() or "unknown"
    cpuinfo = pathlib.Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("model name"):
                cpu_model = line.split(":", 1)[1].strip()
                break

    kernel = platform.release()
    is_wsl = "microsoft" in kernel.lower() or "wsl" in kernel.lower()

    compiler = "unknown"
    for cc in ("gcc", "clang"):
        try:
            out = subprocess.run([cc, "--version"], capture_output=True, text=True, check=True)
            compiler = out.stdout.splitlines()[0].strip()
            break
        except (OSError, subprocess.CalledProcessError):
            continue

    def git_rev(cwd: pathlib.Path) -> str:
        try:
            out = subprocess.run(
                ["git", "rev-parse", "--short=12", "HEAD"],
                cwd=str(cwd),
                capture_output=True,
                text=True,
                check=True,
            )
            return out.stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return "unknown"

    bpath_commit = git_rev(ROOT / "deps" / "bpath")
    if bpath_commit == "unknown":
        bpath_commit = os.environ.get("BPATH_SUBMODULE_COMMIT", "unknown")

    return {
        "os": os_name,
        "kernel": kernel,
        "arch": platform.machine(),
        "cpu_model": cpu_model,
        "threads": os.cpu_count() or 1,
        "is_wsl": is_wsl,
        "compiler": compiler,
        "python_version": platform.python_version(),
        "cli_binary": cli_path.name,
        "bpath_submodule_commit": bpath_commit,
    }


def sha256_if_exists(path: pathlib.Path) -> str | None:
    if not path.exists():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def python_heapq_benchmark(bin_path: pathlib.Path, trials: int = 12) -> dict:
    """Measure pure-Python heapq multi-source Dijkstra on the exact same STRING graph."""
    with open(bin_path, "rb") as f:
        magic = f.read(8)
        assert magic == b"BPBIO001"
        n, m, flags = struct.unpack("<IQI", f.read(16))
        us = struct.unpack(f"<{m}I", f.read(4 * m))
        vs = struct.unpack(f"<{m}I", f.read(4 * m))
        probs = struct.unpack(f"<{m}d", f.read(8 * m))
    adj: list[list[tuple[int, float]]] = [[] for _ in range(n)]
    undir = bool(flags & 2)
    for u, v, p in zip(us, vs, probs):
        w = -math.log(p)
        adj[u].append((v, w))
        if undir:
            adj[v].append((u, w))

    # Measure multi-source Dijkstra (12 disease-gene seeds, matching Guney d_c)
    inf = float("inf")
    times = []
    for t in range(trials):
        seeds = [(t * 97 + k * 53) % n for k in range(12)]
        t0 = time.perf_counter()
        dist = [inf] * n
        pq: list[tuple[float, int]] = []
        for s in seeds:
            dist[s] = 0.0
            pq.append((0.0, s))
        heapq.heapify(pq)
        while pq:
            du, u = heapq.heappop(pq)
            if du > dist[u]:
                continue
            for v, w in adj[u]:
                nd = du + w
                if nd < dist[v]:
                    dist[v] = nd
                    heapq.heappush(pq, (nd, v))
        times.append((time.perf_counter() - t0) * 1000.0)
    times.sort()
    med_ms = times[len(times) // 2]
    return {
        "trials": trials,
        "median_ms_per_call": round(med_ms, 3),
        "projected_64k_calls_sec": round((med_ms * 64064.0) / 1000.0, 1),
    }


def run_cli(cli_path: pathlib.Path, args: list[str]) -> dict:
    res = subprocess.run([str(cli_path)] + args, capture_output=True, text=True, check=True)
    return json.loads(res.stdout)


def summarize_panel_accuracy(panel: dict, panel_out: dict) -> dict:
    true_map = {d["name"]: d["indication"] for d in panel["drugs"]}
    diag_z, off_z, pos_scores, neg_scores, repurposing_hits = [], [], [], [], []
    for cell in panel_out["matrix"]:
        is_known = true_map.get(cell["drug"]) == cell["disease"]
        if is_known:
            diag_z.append(cell["z_score"])
            pos_scores.append(-cell["z_score"])
        else:
            off_z.append(cell["z_score"])
            neg_scores.append(-cell["z_score"])
            if cell["z_score"] <= -2.0:
                repurposing_hits.append(cell)
    diag_z.sort()
    off_z.sort()
    repurposing_hits.sort(key=lambda c: c["z_score"])
    auroc = compute_auroc(pos_scores, neg_scores)
    ci_lo, ci_hi = bootstrap_auroc_ci(pos_scores, neg_scores)
    return {
        "auroc": round(auroc, 4),
        "auroc_ci95_low": ci_lo,
        "auroc_ci95_high": ci_hi,
        "n_positive": len(pos_scores),
        "n_negative": len(neg_scores),
        "median_known_z": round(diag_z[len(diag_z) // 2], 2),
        "median_off_z": round(off_z[len(off_z) // 2], 2),
        "known_z_scores": [round(z, 2) for z in diag_z],
        "top_off_diagonal_candidates": repurposing_hits[:10],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Run STRING v12 bpath-bio benchmarks")
    ap.add_argument("bin_path", nargs="?", type=pathlib.Path, default=DEFAULT_BIN)
    ap.add_argument("--cli", type=pathlib.Path, default=CLI, help="Path to bpath_bio_cli")
    ap.add_argument(
        "--expdb-bin",
        type=pathlib.Path,
        default=DEFAULT_EXPDB_BIN,
        help="Optional text-mining-free (experimental+database) STRING binary",
    )
    ap.add_argument("--perms", type=int, default=1000, help="Monte Carlo permutations")
    ap.add_argument("--out", type=pathlib.Path, default=OUT_JSON, help="Output JSON path")
    ap.add_argument(
        "--allow-wsl",
        action="store_true",
        help="Allow running canonical benchmarks inside WSL2 (refused by default)",
    )
    args = ap.parse_args()

    cli_path = args.cli
    bin_path = args.bin_path
    if not cli_path.exists():
        raise SystemExit(f"CLI not built: {cli_path}")
    if not bin_path.exists():
        raise SystemExit(f"STRING binary missing: {bin_path} (run tools/fetch_string.py first)")

    hw = detect_hardware_provenance(cli_path)
    if hw["is_wsl"] and not args.allow_wsl:
        raise SystemExit(
            f"Refusing to publish WSL2 benchmark results ({hw['kernel']}). "
            "Run on bare-metal Linux (e.g. CachyOS), or pass --allow-wsl for local smoke tests."
        )

    panel = json.loads(PANEL_JSON.read_text(encoding="utf-8"))
    max_ov = assert_zero_leakage(panel)
    ncpu = hw["threads"]
    perms = args.perms

    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False, encoding="utf-8") as tf:
        tsv_path = pathlib.Path(tf.name)
        for d in panel["drugs"]:
            tf.write(f"DRUG\t{d['name']}\t{','.join(d['targets'])}\n")
        for m in panel["diseases"]:
            tf.write(f"DISEASE\t{m['name']}\t{','.join(m['genes'])}\n")

    try:
        print(
            f"Running 8x8 FDA panel (exact Guney mode, 0 target/disease overlap, "
            f"{perms} perms x 64 pairs = {perms * 64:,} runs) on {hw['os']} ({ncpu}T, {hw['cpu_model']})..."
        )
        panel_bpath_mt = run_cli(
            cli_path,
            ["panel", str(bin_path), str(tsv_path), "--perms", str(perms), "--threads", str(ncpu), "--mode", "guney"],
        )
        print(f"  bpath f64 ({ncpu}T, kernel={panel_bpath_mt['detected_kernel']}): {panel_bpath_mt['total_ms']:.1f} ms")

        panel_compact_mt = run_cli(
            cli_path,
            [
                "panel",
                str(bin_path),
                str(tsv_path),
                "--perms",
                str(perms),
                "--threads",
                str(ncpu),
                "--mode",
                "guney",
                "--compact",
            ],
        )
        print(f"  bpath compact f32 ({ncpu}T, 8 B/arc): {panel_compact_mt['total_ms']:.1f} ms")

        panel_heap_mt = run_cli(
            cli_path,
            [
                "panel",
                str(bin_path),
                str(tsv_path),
                "--perms",
                str(perms),
                "--threads",
                str(ncpu),
                "--mode",
                "guney",
                "--force-heap",
            ],
        )
        print(f"  heap4 ({ncpu}T): {panel_heap_mt['total_ms']:.1f} ms")

        # Single-thread timing on 200 perms (12,864 multi-source runs) for clean 1T comparison
        panel_bpath_1t = run_cli(
            cli_path,
            ["panel", str(bin_path), str(tsv_path), "--perms", "200", "--threads", "1", "--mode", "guney"],
        )
        panel_compact_1t = run_cli(
            cli_path,
            [
                "panel",
                str(bin_path),
                str(tsv_path),
                "--perms",
                "200",
                "--threads",
                "1",
                "--mode",
                "guney",
                "--compact",
            ],
        )
        panel_heap_1t = run_cli(
            cli_path,
            [
                "panel",
                str(bin_path),
                str(tsv_path),
                "--perms",
                "200",
                "--threads",
                "1",
                "--mode",
                "guney",
                "--force-heap",
            ],
        )
        print(
            f"  1T (200 perms): compact_f32={panel_compact_1t['total_ms']:.1f} ms, "
            f"bpath_f64={panel_bpath_1t['total_ms']:.1f} ms vs "
            f"heap4={panel_heap_1t['total_ms']:.1f} ms "
            f"(f64 {panel_heap_1t['total_ms'] / panel_bpath_1t['total_ms']:.2f}x, "
            f"compact {panel_heap_1t['total_ms'] / panel_compact_1t['total_ms']:.2f}x)"
        )

        # Menche et al. (Science 2015) / Cheng et al. (Nat. Commun. 2019) drug-drug network separation
        print("Running Menche/Cheng Drug-Drug Network Separation s_AB across all 28 FDA drug pairs...")
        drug_sep = run_cli(cli_path, ["separation", str(bin_path), "--panel", str(tsv_path)])
        print(f"  28 FDA drug pairs evaluated in {drug_sep['total_ms']:.2f} ms")

        # Optional text-mining-free (experimental + database channels) sensitivity check
        expdb_summary = None
        if args.expdb_bin and args.expdb_bin.exists():
            print("Running text-mining-free sensitivity check (STRING experimental+database >= 700)...")
            expdb_panel = run_cli(
                cli_path,
                [
                    "panel",
                    str(args.expdb_bin),
                    str(tsv_path),
                    "--perms",
                    str(perms),
                    "--threads",
                    str(ncpu),
                    "--mode",
                    "guney",
                ],
            )
            expdb_acc = summarize_panel_accuracy(panel, expdb_panel)
            expdb_summary = {
                "source": "STRING v12 Human PPI (experimental + database channels only, combined >= 700; zero text-mining)",
                "proteins": expdb_panel["n"],
                "directed_arcs": expdb_panel["m"],
                "undirected_edges": expdb_panel["m"] // 2,
                "total_ms_bpath_mt": round(expdb_panel["total_ms"], 2),
                **expdb_acc,
            }
            print(
                f"  exp+db ({expdb_panel['n']:,} proteins): AUROC={expdb_acc['auroc']:.4f} "
                f"(95% CI [{expdb_acc['auroc_ci95_low']:.3f}, {expdb_acc['auroc_ci95_high']:.3f}]), "
                f"median known Z={expdb_acc['median_known_z']:+.2f} vs off {expdb_acc['median_off_z']:+.2f}"
            )
    finally:
        tsv_path.unlink(missing_ok=True)

    acc = summarize_panel_accuracy(panel, panel_bpath_mt)
    compact_acc = summarize_panel_accuracy(panel, panel_compact_mt)
    print(
        f"  Biological validation (zero-leakage Guney): AUROC={acc['auroc']:.4f} "
        f"(compact f32 AUROC={compact_acc['auroc']:.4f}, "
        f"95% CI [{acc['auroc_ci95_low']:.3f}, {acc['auroc_ci95_high']:.3f}]), "
        f"median known Z={acc['median_known_z']:+.2f}, median off-indication Z={acc['median_off_z']:+.2f}, "
        f"strong off-diagonal hits (Z<=-2): {len(acc['top_off_diagonal_candidates'])}"
    )

    # Pure-Python heapq baseline timing
    print("Benchmarking pure-Python heapq baseline on same STRING v12 graph...")
    py_bench = python_heapq_benchmark(bin_path, trials=12)
    bpath_mt_per_call = panel_bpath_mt["total_ms"] / (64.0 * (perms + 1))
    compact_mt_per_call = panel_compact_mt["total_ms"] / (64.0 * (perms + 1))
    bpath_1t_per_call = panel_bpath_1t["total_ms"] / (64.0 * 201.0)
    compact_1t_per_call = panel_compact_1t["total_ms"] / (64.0 * 201.0)
    heap_1t_per_call = panel_heap_1t["total_ms"] / (64.0 * 201.0)
    print(
        f"  Python heapq: {py_bench['median_ms_per_call']:.2f} ms/call vs "
        f"bpath f64 1T: {bpath_1t_per_call:.3f} ms/call ({py_bench['median_ms_per_call'] / bpath_1t_per_call:.1f}x) vs "
        f"compact f32 1T: {compact_1t_per_call:.3f} ms/call ({py_bench['median_ms_per_call'] / compact_1t_per_call:.1f}x) vs "
        f"compact f32 {ncpu}T: {compact_mt_per_call:.4f} ms/call ({py_bench['median_ms_per_call'] / compact_mt_per_call:.1f}x)"
    )

    # Perturbation / Bypass / Synthetic Lethality panels
    sl_results = []
    for sp in panel["perturbation_panels"]:
        print(f"Running Synthetic Lethality panel: {sp['name']}...")
        res = run_cli(
            cli_path,
            [
                "sl",
                str(bin_path),
                "--sources",
                ",".join(sp["sources"]),
                "--effectors",
                ",".join(sp["effectors"]),
                "--candidates",
                ",".join(sp["candidates"]),
                "--bypass-dst",
                sp["bypass_dst"],
                "--min-conf",
                str(sp["min_confidence"]),
                "--threads",
                str(ncpu),
            ],
        )
        res["panel_name"] = sp["name"]
        res["sources"] = sp["sources"]
        res["effectors"] = sp["effectors"]
        res["min_confidence"] = sp["min_confidence"]
        sl_results.append(res)
        top = res["top_pairs"][0] if res["top_pairs"] else {}
        print(
            f"  {res['num_pairs']} pairs in {res['ms']:.1f} ms | top synergy: {top.get('u')}+{top.get('v')} "
            f"(synergy={top.get('synergy', 0):.4f}, delta_uv={top.get('delta_uv', 0):.4f})"
        )

    # Parallel Brandes Betweenness
    print("Running Deterministic Parallel Brandes Betweenness (all proteins, min_conf=0.50)...")
    bc_local = run_cli(
        cli_path,
        ["betweenness", str(bin_path), "--min-conf", "0.50", "--threads", str(ncpu), "--top", "20"],
    )
    print(
        f"  All {bc_local['sources_evaluated']:,} proteins (tau=0.50) in {bc_local['ms']:.1f} ms | "
        f"top #1: {bc_local['top_bottlenecks'][0]['gene']}"
    )

    print("Running Deterministic Parallel Brandes Betweenness (512 stratified sources, unbounded)...")
    bc_global = run_cli(
        cli_path,
        ["betweenness", str(bin_path), "--sources", "512", "--threads", str(ncpu), "--top", "20"],
    )
    print(
        f"  512 sources (unbounded) in {bc_global['ms']:.1f} ms | "
        f"top #1: {bc_global['top_bottlenecks'][0]['gene']}"
    )

    # Interactome Voronoi partitioning (8 B/arc compact mode, RTK + DDR receptor panel)
    print("Running Interactome Voronoi Partitioning (8 B/arc compact mode, RTK + DDR receptors, tau=0.50)...")
    voronoi_rtk = run_cli(
        cli_path,
        [
            "voronoi",
            str(bin_path),
            "--seeds",
            "EGFR,ERBB2,MET,IGF1R,ATM,ATR",
            "--min-conf",
            "0.50",
            "--top",
            "15",
        ],
    )
    print(
        f"  Partitioned {voronoi_rtk['settled_proteins']:,} human proteins into 6 receptor territories in "
        f"{voronoi_rtk['ms']:.2f} ms"
    )

    # Advanced signaling pathways: Bi-ALT(16), Arc-State Turn Restrictions, FIFO Circadian
    print("Running Advanced Signaling Pathway benchmarks (Bi-ALT, Turn Restrictions, Circadian)...")
    pw_uni = run_cli(cli_path, ["pathway", str(bin_path), "TLR4", "BRCA2", "--repeats", "200"])
    pw_alt = run_cli(cli_path, ["pathway", str(bin_path), "TLR4", "BRCA2", "--landmarks", "16", "--repeats", "200"])
    pw_egfr_base = run_cli(cli_path, ["pathway", str(bin_path), "EGFR", "MYC", "--repeats", "100"])
    forbid_spec = ""
    circ_hub = "TP53"
    if len(pw_egfr_base["path"]) >= 3:
        u0, v0, w0 = pw_egfr_base["path"][0], pw_egfr_base["path"][1], pw_egfr_base["path"][2]
        forbid_spec = f"{u0}:{v0}:{w0}"
        circ_hub = v0
    pw_turns = run_cli(
        cli_path,
        [
            "pathway",
            str(bin_path),
            "EGFR",
            "MYC",
            "--forbid-triplets",
            forbid_spec,
            "--no-backtrack",
            "--repeats",
            "100",
        ],
    )
    circ_spec = f"{circ_hub}:12:2.5"
    pw_circ_t0 = run_cli(
        cli_path,
        ["pathway", str(bin_path), "EGFR", "MYC", "--depart", "0", "--circadian", circ_spec, "--repeats", "100"],
    )
    pw_circ_t12 = run_cli(
        cli_path,
        ["pathway", str(bin_path), "EGFR", "MYC", "--depart", "12", "--circadian", circ_spec, "--repeats", "100"],
    )
    print(
        f"  TLR4->BRCA2: sublinear={pw_uni['query_ms']:.4f} ms vs Bi-ALT(16)={pw_alt['query_ms']:.4f} ms "
        f"({pw_uni['query_ms'] / max(pw_alt['query_ms'], 1e-6):.2f}x) | "
        f"Turn-constrained EGFR->MYC ({forbid_spec} forbidden): {' -> '.join(pw_turns['path'])}"
    )

    csr_bytes = panel_bpath_mt["csr_bytes"]
    compact_bytes = panel_bpath_mt["compact_bytes"]
    ram_saving_pct = round(100.0 * (1.0 - compact_bytes / csr_bytes), 1) if csr_bytes else 0.0
    hw["detected_simd_kernel"] = panel_bpath_mt["detected_kernel"]

    sep_pairs_sorted = sorted(drug_sep["drug_pairs"], key=lambda r: r["s_ab"])
    drug_sep_summary = {
        "num_drugs": drug_sep["num_drugs"],
        "num_pairs": len(drug_sep["drug_pairs"]),
        "total_ms": round(drug_sep["total_ms"], 3),
        "most_overlapping": sep_pairs_sorted[:6],
        "most_separated": list(reversed(sep_pairs_sorted[-6:])),
        "all_pairs": drug_sep["drug_pairs"],
    }

    data_dir = bin_path.parent
    summary = {
        "graph": {
            "source": "STRING v12 Human PPI (TaxID 9606, combined_score >= 700, CC-BY-4.0)",
            "proteins": panel_bpath_mt["n"],
            "directed_arcs": panel_bpath_mt["m"],
            "undirected_edges": panel_bpath_mt["m"] // 2,
            "csr_bytes": csr_bytes,
            "compact_bytes": compact_bytes,
            "compact_ram_saving_pct": ram_saving_pct,
            "info_sha256": sha256_if_exists(data_dir / "9606.protein.info.v12.0.txt.gz"),
            "links_sha256": sha256_if_exists(data_dir / "9606.protein.links.v12.0.txt.gz"),
        },
        "hardware": hw,
        "drug_repurposing": {
            "mode": "guney",
            "detected_kernel": panel_bpath_mt["detected_kernel"],
            "max_target_disease_overlap": max_ov,
            "perms": perms,
            "total_ms_bpath_mt": round(panel_bpath_mt["total_ms"], 2),
            "total_ms_compact_mt": round(panel_compact_mt["total_ms"], 2),
            "total_ms_heap_mt": round(panel_heap_mt["total_ms"], 2),
            "speedup_mt_vs_heap": round(panel_heap_mt["total_ms"] / panel_bpath_mt["total_ms"], 2),
            "speedup_compact_mt_vs_heap": round(panel_heap_mt["total_ms"] / panel_compact_mt["total_ms"], 2),
            "ms_per_call_bpath_1t": round(bpath_1t_per_call, 4),
            "ms_per_call_compact_1t": round(compact_1t_per_call, 4),
            "ms_per_call_heap_1t": round(heap_1t_per_call, 4),
            "speedup_1t_vs_heap": round(heap_1t_per_call / bpath_1t_per_call, 2),
            "speedup_compact_1t_vs_heap": round(heap_1t_per_call / compact_1t_per_call, 2),
            "ms_per_call_bpath_mt_eff": round(bpath_mt_per_call, 5),
            "ms_per_call_compact_mt_eff": round(compact_mt_per_call, 5),
            "python_heapq": py_bench,
            "speedup_1t_vs_python": round(py_bench["median_ms_per_call"] / bpath_1t_per_call, 1),
            "speedup_compact_1t_vs_python": round(py_bench["median_ms_per_call"] / compact_1t_per_call, 1),
            "speedup_mt_vs_python": round(py_bench["median_ms_per_call"] / bpath_mt_per_call, 1),
            "speedup_compact_mt_vs_python": round(py_bench["median_ms_per_call"] / compact_mt_per_call, 1),
            "compact_f32_auroc": compact_acc["auroc"],
            **acc,
            "drugs": panel_bpath_mt["drugs"],
            "diseases": panel_bpath_mt["diseases"],
            "matrix": panel_bpath_mt["matrix"],
        },
        "drug_repurposing_no_textmining": expdb_summary,
        "drug_separation": drug_sep_summary,
        "voronoi_rtk_ddr": voronoi_rtk,
        "advanced_pathways": {
            "p2p_sublinear": pw_uni,
            "p2p_bi_alt_16": pw_alt,
            "bi_alt_query_speedup": round(pw_uni["query_ms"] / max(pw_alt["query_ms"], 1e-6), 2),
            "egfr_myc_unconstrained": pw_egfr_base,
            "egfr_myc_forbidden_triplet": forbid_spec,
            "egfr_myc_turn_constrained": pw_turns,
            "circadian_spec": circ_spec,
            "egfr_myc_circadian_0h": pw_circ_t0,
            "egfr_myc_circadian_12h": pw_circ_t12,
        },
        "synthetic_lethality": sl_results,
        "betweenness_local_tau050": bc_local,
        "betweenness_global_512": bc_global,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote verified STRING v12 results -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
