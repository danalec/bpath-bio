#!/usr/bin/env python3
"""Run end-to-end real STRING v12 Human PPI experiments & benchmarks for bpath-bio.

Measures:
  1. 8x8 FDA Drug-Disease Network Proximity (64 pairs x 1,000 degree-preserving
     permutations = 64,000 multi-source runs): AUROC, diagonal vs off-diagonal
     Z-scores, and wall-clock speedup (bpath MT vs bpath 1T vs 4-ary heap 1T/MT
     vs pure-Python heapq Dijkstra).
  2. Dynamic In-Silico Perturbation, Bypass/Escape Pathways & Pairwise Synthetic
     Lethality on two real oncology signaling panels (MAPK/RTK & DNA Repair).
  3. Parallel Brandes Betweenness Centrality powered by bpath_query_sparse_ws.

Writes canonical JSON results to results/string_v12_results.json.
"""

from __future__ import annotations

import heapq
import json
import math
import os
import pathlib
import struct
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
CLI = ROOT / "build" / "release" / "bpath_bio_cli"
PANEL_JSON = ROOT / "data" / "fda_panel.json"
DEFAULT_BIN = ROOT / "data" / "string_v12" / "human_string_v12_s700.bin"
OUT_JSON = ROOT / "results" / "string_v12_results.json"


def compute_auroc(scores: list[tuple[float, int]]) -> float:
    """Exact Mann-Whitney AUROC for (higher_is_better_score, is_positive)."""
    pos = [s for s, y in scores if y == 1]
    neg = [s for s, y in scores if y == 0]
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


def python_heapq_benchmark(bin_path: pathlib.Path, trials: int = 16) -> dict:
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

    # Measure multi-source Dijkstra (3 seeds) for `trials` calls
    INF = float("inf")
    times = []
    for t in range(trials):
        seeds = [(t * 97 + k * 53) % n for k in range(3)]
        t0 = time.perf_counter()
        dist = [INF] * n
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


def run_cli(args: list[str]) -> dict:
    res = subprocess.run([str(CLI)] + args, capture_output=True, text=True, check=True)
    return json.loads(res.stdout)


def main() -> int:
    bin_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_BIN
    if not CLI.exists():
        raise SystemExit(f"CLI not built: {CLI}")
    if not bin_path.exists():
        raise SystemExit(f"STRING binary missing: {bin_path} (run tools/fetch_string.py first)")

    panel = json.loads(PANEL_JSON.read_text(encoding="utf-8"))
    ncpu = os.cpu_count() or 1
    perms = 1000

    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False, encoding="utf-8") as tf:
        tsv_path = pathlib.Path(tf.name)
        for d in panel["drugs"]:
            tf.write(f"DRUG\t{d['name']}\t{','.join(d['targets'])}\n")
        for m in panel["diseases"]:
            tf.write(f"DISEASE\t{m['name']}\t{','.join(m['genes'])}\n")

    try:
        print(f"Running 8x8 FDA Drug-Disease panel ({perms} perms x 64 pairs = {perms*64:,} runs) on {ncpu} threads...")
        panel_bpath_mt = run_cli(["panel", str(bin_path), str(tsv_path), "--perms", str(perms), "--threads", str(ncpu)])
        print(f"  bpath ({ncpu}T): {panel_bpath_mt['total_ms']:.1f} ms")

        panel_heap_mt = run_cli(["panel", str(bin_path), str(tsv_path), "--perms", str(perms), "--threads", str(ncpu), "--force-heap"])
        print(f"  heap4 ({ncpu}T): {panel_heap_mt['total_ms']:.1f} ms")

        # Single-thread timing on 200 perms (12,864 multi-source runs) for clean 1T comparison
        panel_bpath_1t = run_cli(["panel", str(bin_path), str(tsv_path), "--perms", "200", "--threads", "1"])
        panel_heap_1t = run_cli(["panel", str(bin_path), str(tsv_path), "--perms", "200", "--threads", "1", "--force-heap"])
        print(f"  1T (200 perms): bpath={panel_bpath_1t['total_ms']:.1f} ms vs heap4={panel_heap_1t['total_ms']:.1f} ms "
              f"({panel_heap_1t['total_ms']/panel_bpath_1t['total_ms']:.2f}x)")
    finally:
        tsv_path.unlink(missing_ok=True)

    # Biological accuracy metrics (AUROC & diagonal vs off-diagonal Z-scores)
    true_map = {d["name"]: d["indication"] for d in panel["drugs"]}
    diag_z, off_z, roc_items, repurposing_hits = [], [], [], []
    for cell in panel_bpath_mt["matrix"]:
        is_known = 1 if true_map.get(cell["drug"]) == cell["disease"] else 0
        roc_items.append((-cell["z_score"], is_known))
        if is_known:
            diag_z.append(cell["z_score"])
        else:
            off_z.append(cell["z_score"])
            if cell["z_score"] <= -2.0:
                repurposing_hits.append(cell)
    diag_z.sort()
    off_z.sort()
    repurposing_hits.sort(key=lambda c: c["z_score"])
    auroc = compute_auroc(roc_items)
    print(f"  Biological validation: AUROC={auroc:.4f}, median known Z={diag_z[len(diag_z)//2]:.2f}, "
          f"median off-indication Z={off_z[len(off_z)//2]:.2f}, strong off-diagonal hits (Z<=-2): {len(repurposing_hits)}")

    # Pure-Python heapq baseline timing
    print("Benchmarking pure-Python heapq baseline on same STRING v12 graph...")
    py_bench = python_heapq_benchmark(bin_path, trials=12)
    bpath_mt_per_call = panel_bpath_mt["total_ms"] / (64.0 * (perms + 1))
    bpath_1t_per_call = panel_bpath_1t["total_ms"] / (64.0 * 201.0)
    heap_1t_per_call = panel_heap_1t["total_ms"] / (64.0 * 201.0)
    print(f"  Python heapq: {py_bench['median_ms_per_call']:.2f} ms/call vs "
          f"bpath 1T: {bpath_1t_per_call:.3f} ms/call ({py_bench['median_ms_per_call']/bpath_1t_per_call:.1f}x) vs "
          f"bpath {ncpu}T: {bpath_mt_per_call:.4f} ms/call ({py_bench['median_ms_per_call']/bpath_mt_per_call:.1f}x)")

    # Perturbation / Bypass / Synthetic Lethality panels
    sl_results = []
    for sp in panel["perturbation_panels"]:
        print(f"Running Synthetic Lethality panel: {sp['name']}...")
        res = run_cli([
            "sl", str(bin_path),
            "--sources", ",".join(sp["sources"]),
            "--effectors", ",".join(sp["effectors"]),
            "--candidates", ",".join(sp["candidates"]),
            "--bypass-dst", sp["bypass_dst"],
            "--min-conf", str(sp["min_confidence"]),
            "--threads", str(ncpu),
        ])
        res["panel_name"] = sp["name"]
        res["sources"] = sp["sources"]
        res["effectors"] = sp["effectors"]
        res["min_confidence"] = sp["min_confidence"]
        sl_results.append(res)
        top = res["top_pairs"][0] if res["top_pairs"] else {}
        print(f"  {res['num_pairs']} pairs in {res['ms']:.1f} ms | top synergy: {top.get('u')}+{top.get('v')} "
              f"(synergy={top.get('synergy', 0):.4f}, delta_uv={top.get('delta_uv', 0):.4f})")

    # Parallel Brandes Betweenness (confidence-bounded local signaling bottlenecks across ALL proteins, plus global sample)
    print("Running Parallel Brandes Betweenness (all proteins, min_conf=0.50)...")
    bc_local = run_cli(["betweenness", str(bin_path), "--min-conf", "0.50", "--threads", str(ncpu), "--top", "20"])
    print(f"  All {bc_local['sources_evaluated']:,} proteins (tau=0.50) in {bc_local['ms']:.1f} ms | top #1: {bc_local['top_bottlenecks'][0]['gene']}")

    print("Running Parallel Brandes Betweenness (512 stratified sources, unbounded)...")
    bc_global = run_cli(["betweenness", str(bin_path), "--sources", "512", "--threads", str(ncpu), "--top", "20"])
    print(f"  512 sources (unbounded) in {bc_global['ms']:.1f} ms | top #1: {bc_global['top_bottlenecks'][0]['gene']}")

    summary = {
        "graph": {
            "source": "STRING v12 Human PPI (TaxID 9606, combined_score >= 700, CC-BY-4.0)",
            "proteins": panel_bpath_mt["n"],
            "directed_arcs": panel_bpath_mt["m"],
            "undirected_edges": panel_bpath_mt["m"] // 2,
        },
        "hardware": {
            "threads": ncpu,
        },
        "drug_repurposing": {
            "perms": perms,
            "total_ms_bpath_mt": round(panel_bpath_mt["total_ms"], 2),
            "total_ms_heap_mt": round(panel_heap_mt["total_ms"], 2),
            "speedup_mt_vs_heap": round(panel_heap_mt["total_ms"] / panel_bpath_mt["total_ms"], 2),
            "ms_per_call_bpath_1t": round(bpath_1t_per_call, 4),
            "ms_per_call_heap_1t": round(heap_1t_per_call, 4),
            "speedup_1t_vs_heap": round(heap_1t_per_call / bpath_1t_per_call, 2),
            "ms_per_call_bpath_mt_eff": round(bpath_mt_per_call, 5),
            "python_heapq": py_bench,
            "speedup_1t_vs_python": round(py_bench["median_ms_per_call"] / bpath_1t_per_call, 1),
            "speedup_mt_vs_python": round(py_bench["median_ms_per_call"] / bpath_mt_per_call, 1),
            "auroc": round(auroc, 4),
            "median_known_z": round(diag_z[len(diag_z) // 2], 2),
            "median_off_z": round(off_z[len(off_z) // 2], 2),
            "known_z_scores": [round(z, 2) for z in diag_z],
            "drugs": panel_bpath_mt["drugs"],
            "diseases": panel_bpath_mt["diseases"],
            "matrix": panel_bpath_mt["matrix"],
            "top_off_diagonal_candidates": repurposing_hits[:10],
        },
        "synthetic_lethality": sl_results,
        "betweenness_local_tau050": bc_local,
        "betweenness_global_512": bc_global,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote verified STRING v12 results -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
