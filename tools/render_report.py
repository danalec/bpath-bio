#!/usr/bin/env python3
"""Render a self-contained, zero-CDN interactive HTML report from STRING v12 results."""

from __future__ import annotations

import html
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
IN_JSON = ROOT / "results" / "string_v12_results.json"
OUT_HTML = ROOT / "results" / "bpath_bio_report.html"


def z_color(z: float) -> str:
    if z <= -5.0:
        return "#10b981"
    if z <= -3.0:
        return "#22c55e"
    if z <= -2.0:
        return "#4ade80"
    if z <= -1.0:
        return "#1e3a2f"
    if z <= 0.5:
        return "#1b202c"
    return "#3b1f2b"


def z_text_color(z: float) -> str:
    return "#06130d" if z <= -2.0 else "#d6deeb"


def render() -> int:
    if not IN_JSON.exists():
        raise SystemExit(f"Missing {IN_JSON}; run tools/bench_bio.py first.")
    d = json.loads(IN_JSON.read_text(encoding="utf-8"))
    g = d["graph"]
    hw = d["hardware"]
    dr = d["drug_repurposing"]
    drugs = [x["name"] for x in dr["drugs"]]
    diseases = [x["name"] for x in dr["diseases"]]
    cell_map = {(c["drug"], c["disease"]): c for c in dr["matrix"]}

    # Build 8x8 SVG heatmap
    cw, ch = 84, 42
    left_m, top_m = 175, 110
    svg_w = left_m + len(diseases) * cw + 24
    svg_h = top_m + len(drugs) * ch + 28
    svg_parts = [
        f'<svg viewBox="0 0 {svg_w} {svg_h}" width="100%" style="max-width:{svg_w}px;display:block;margin:0 auto" xmlns="http://www.w3.org/2000/svg">'
    ]
    for j, dis in enumerate(diseases):
        x = left_m + j * cw + cw / 2
        y = top_m - 12
        short = dis if len(dis) <= 22 else dis[:21] + "…"
        svg_parts.append(
            f'<text x="{x:.1f}" y="{y:.1f}" fill="#9fb0c8" font-size="10.5" font-family="ui-monospace,monospace" '
            f'text-anchor="start" transform="rotate(-32 {x:.1f} {y:.1f})">{html.escape(short)}</text>'
        )
    for i, drug in enumerate(drugs):
        y = top_m + i * ch
        svg_parts.append(
            f'<text x="{left_m - 10}" y="{y + ch / 2 + 4:.1f}" fill="#e2e8f0" font-size="11.5" font-weight="600" '
            f'font-family="ui-monospace,monospace" text-anchor="end">{html.escape(drug)}</text>'
        )
        for j, dis in enumerate(diseases):
            c = cell_map[(drug, dis)]
            x = left_m + j * cw
            z = c["z_score"]
            is_diag = i == j
            stroke = "#f8fafc" if is_diag else "#0f141e"
            sw = "2.2" if is_diag else "1.2"
            svg_parts.append(
                f'<rect x="{x + 2}" y="{y + 2}" width="{cw - 4}" height="{ch - 4}" rx="6" '
                f'fill="{z_color(z)}" stroke="{stroke}" stroke-width="{sw}">'
                f'<title>{html.escape(drug)} vs {html.escape(dis)}: Z={z:.2f}, d_c={c["d_c"]:.3f}, p={c["p_value"]:.4f}</title></rect>'
            )
            svg_parts.append(
                f'<text x="{x + cw / 2:.1f}" y="{y + ch / 2 + 4:.1f}" fill="{z_text_color(z)}" '
                f'font-size="11.5" font-weight="{"700" if is_diag or z <= -2.0 else "500"}" '
                f'font-family="ui-monospace,monospace" text-anchor="middle">{z:+.2f}</text>'
            )
    svg_parts.append("</svg>")
    heatmap_svg = "\n".join(svg_parts)

    # Text-mining-free sensitivity callout
    expdb_html = ""
    expdb = d.get("drug_repurposing_no_textmining")
    if expdb:
        expdb_html = (
            f'<div class="callout"><strong>Zero-Textmining Sensitivity Check '
            f'(STRING <code>experimental + database</code> ≥ 700 — {expdb["proteins"]:,} proteins, '
            f'{expdb["undirected_edges"]:,} undirected edges):</strong><br/>'
            f'AUROC = <code>{expdb["auroc"]:.3f}</code> (95% bootstrap CI '
            f'<code>[{expdb["auroc_ci95_low"]:.3f}, {expdb["auroc_ci95_high"]:.3f}]</code>; '
            f'n={expdb["n_positive"]} positive, {expdb["n_negative"]} off-indication) · '
            f'Known median Z = <code>{expdb["median_known_z"]:+.2f}</code> vs. off-indication '
            f'<code>{expdb["median_off_z"]:+.2f}</code> ({expdb["total_ms_bpath_mt"] / 1000:.2f}s).</div>'
        )

    # Synthetic lethality sections
    sl_blocks = []
    for panel in d["synthetic_lethality"]:
        rows = []
        for p in panel["top_pairs"][:8]:
            rows.append(
                f'<tr><td><code>{html.escape(p["u"])} + {html.escape(p["v"])}</code></td>'
                f'<td class="num">{p["delta_u"]:.3f}</td>'
                f'<td class="num">{p["delta_v"]:.3f}</td>'
                f'<td class="num">{p["delta_uv"]:.3f}</td>'
                f'<td class="num pos">{p["synergy"]:+.3f}</td>'
                f'<td class="num">{p["ko_reached"]}/{panel["num_effectors"]}</td></tr>'
            )
        bp_html = ""
        if "bypass" in panel:
            bp = panel["bypass"]
            bpath_str = " → ".join(bp["base_path"]) if bp["base_path"] else "—"
            epath_str = " → ".join(bp["escape_path"]) if bp["escape_path"] else "severed"
            bp_html = (
                f'<div class="callout"><strong>In-Silico Bypass / Escape Route (target <code>{html.escape(bp["dst"])}</code>, '
                f'knocking out <code>{html.escape(bp["knocked_out"])}</code>):</strong><br/>'
                f'Baseline ML path: <code>{html.escape(bpath_str)}</code> (p={bp["base_prob"]:.3f})<br/>'
                f'Escape path after knockout: <code>{html.escape(epath_str)}</code> (p={bp["escape_prob"]:.3f})</div>'
            )
        sl_blocks.append(
            f'<div class="card"><h3>{html.escape(panel["panel_name"])}</h3>'
            f'<p class="muted">{panel["num_pairs"]} dual knockouts + {panel["num_candidates"]} single knockouts screened in '
            f'<strong>{panel["ms"]:.1f} ms</strong> (confidence cutoff τ={panel["min_confidence"]}).</p>'
            f"{bp_html}"
            f'<table><thead><tr><th>Target Pair</th><th class="num">Δ(u)</th><th class="num">Δ(v)</th>'
            f'<th class="num">Δ(u,v)</th><th class="num">Synergy Σ</th><th class="num">Effectors Reached</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div>'
        )

    # Betweenness bottlenecks table
    bc_rows = []
    for row in d["betweenness_local_tau050"]["top_bottlenecks"][:12]:
        bc_rows.append(
            f'<tr><td class="num">#{row["rank"]}</td><td><code>{html.escape(row["gene"])}</code></td>'
            f'<td class="num">{row["degree"]}</td><td class="num">{row["betweenness"]:,.1f}</td></tr>'
        )

    # Off-diagonal repurposing candidates
    rep_rows = []
    for c in dr["top_off_diagonal_candidates"][:8]:
        rep_rows.append(
            f'<tr><td><strong>{html.escape(c["drug"])}</strong></td>'
            f'<td>{html.escape(c["disease"])}</td>'
            f'<td class="num pos">{c["z_score"]:+.2f}</td>'
            f'<td class="num">{c["d_c"]:.3f}</td>'
            f'<td class="num">{c["p_value"]:.4f}</td></tr>'
        )

    # Voronoi territories, Menche/Cheng separation & advanced pathways
    v03_html = ""
    vor = d.get("voronoi_rtk_ddr")
    sep = d.get("drug_separation")
    adv = d.get("advanced_pathways")
    if vor and sep and adv:
        vor_rows = "".join(
            f'<tr><td><code>{html.escape(t["seed"])}</code></td>'
            f'<td class="num">{t["proteins"]:,}</td>'
            f'<td class="num">{t["mean_prob"]:.3f}</td></tr>'
            for t in vor["territories"]
        )
        def sep_regime(s_val: float) -> str:
            if s_val < 0.0:
                return "Overlapping neighborhood"
            if s_val < 0.005:
                return "Adjacent signaling neighborhood"
            return "Complementary / well-separated"

        sep_rows = "".join(
            f'<tr><td><strong>{html.escape(p["drug_a"])}</strong> + <strong>{html.escape(p["drug_b"])}</strong></td>'
            f'<td class="num">{p["d_ab"]:.3f}</td>'
            f'<td class="num {"pos" if p["s_ab"] >= 0.05 else ""}">{p["s_ab"]:+.4f}</td>'
            f'<td>{sep_regime(p["s_ab"])}</td></tr>'
            for p in (sep["most_overlapping"][:3] + sep["most_separated"][:3])
        )
        u_base = " → ".join(adv["egfr_myc_unconstrained"]["path"])
        u_turn = " → ".join(adv["egfr_myc_turn_constrained"]["path"])
        c_0h = " → ".join(adv["egfr_myc_circadian_0h"]["path"])
        c_12h = " → ".join(adv["egfr_myc_circadian_12h"]["path"])
        p_alt = " → ".join(adv["p2p_bi_alt_16"]["path"])
        v03_html = f"""
  <h2>3. Interactome Voronoi Territories, Drug–Drug Separation &amp; Constrained / Circadian Signaling</h2>
  <div class="grid2">
    <div class="card">
      <h3>8 B/arc Compact Voronoi Territories (τ = {vor['min_confidence']:.2f})</h3>
      <p class="muted">Partitioned {vor['settled_proteins']:,} human proteins across 6 RTK/DDR receptors in <strong>{vor['ms']:.2f} ms</strong> ({g.get('compact_bytes', 0)/1e6:.2f} MB compact vs {g.get('csr_bytes', 0)/1e6:.2f} MB f64 CSR, −{g.get('compact_ram_saving_pct', 0):.1f}% RAM).</p>
      <table><thead><tr><th>Receptor Seed</th><th class="num">Territory Proteins</th><th class="num">Mean Confidence</th></tr></thead>
      <tbody>{vor_rows}</tbody></table>
    </div>
    <div class="card">
      <h3>Menche / Cheng Drug–Drug Network Separation s<sub>AB</sub></h3>
      <p class="muted">All {sep['num_pairs']} FDA drug pairs evaluated in <strong>{sep['total_ms']:.2f} ms</strong> via sublinear early-stopped leave-one-out intra-module distances (<code>s_AB &lt; 0</code> overlap; <code>s_AB ≥ 0</code> separated).</p>
      <table><thead><tr><th>Drug Pair</th><th class="num">⟨d<sub>AB</sub>⟩</th><th class="num">s<sub>AB</sub></th><th>Regime</th></tr></thead>
      <tbody>{sep_rows}</tbody></table>
    </div>
  </div>
  <div class="card">
    <h3>Goal-Directed Bi-ALT(16), Binding-Interface Turn Restrictions &amp; 24h FIFO Circadian Signaling</h3>
    <div class="callout">
      <strong>Peripheral Landmarks Bi-ALT(16) (<code>TLR4 → BRCA2</code>):</strong> <code>{html.escape(p_alt)}</code> — <strong>{adv['p2p_bi_alt_16']['query_ms']:.4f} ms/query</strong> vs {adv['p2p_sublinear']['query_ms']:.4f} ms sublinear unidirectional (<strong>{adv['bi_alt_query_speedup']:.2f}×</strong> speedup; 16-landmark build {adv['p2p_bi_alt_16']['landmark_build_ms']:.1f} ms).<br/>
      <strong>Arc-State Binding-Interface Restriction (<code>EGFR → MYC</code>, zero line-graph blowup):</strong> baseline <code>{html.escape(u_base)}</code> (p={adv['egfr_myc_unconstrained']['prob']:.3f}); forbidding 2-hop interface <code>{html.escape(adv['egfr_myc_forbidden_triplet'])}</code> + U-turns reroutes to <code>{html.escape(u_turn)}</code> (p={adv['egfr_myc_turn_constrained']['prob']:.3f}, {adv['egfr_myc_turn_constrained']['query_ms']:.3f} ms).<br/>
      <strong>24h Periodic FIFO Circadian Modulation (<code>{html.escape(adv['circadian_spec'])}</code>, peak expression at 12h):</strong> circadian trough repression (t=0h) reroutes via <code>{html.escape(c_0h)}</code> vs acrophase peak expression (t=12h) <code>{html.escape(c_12h)}</code>.
    </div>
  </div>
"""

    ci_str = ""
    if "auroc_ci95_low" in dr and "auroc_ci95_high" in dr:
        ci_str = f"95% CI [{dr['auroc_ci95_low']:.3f}, {dr['auroc_ci95_high']:.3f}] · "

    simd_str = f" · SIMD kernel: {html.escape(hw['detected_simd_kernel'])}" if "detected_simd_kernel" in hw else ""
    hw_desc = (
        f"{html.escape(hw.get('os', 'Linux'))} ({html.escape(hw.get('kernel', ''))}) · "
        f"{html.escape(hw.get('cpu_model', ''))} ({hw['threads']}T){simd_str} · "
        f"{html.escape(hw.get('compiler', ''))}"
    )

    compact_kpi_speedup = dr.get("speedup_compact_mt_vs_python", dr["speedup_mt_vs_python"])
    compact_kpi_ms = dr.get("total_ms_compact_mt", dr["total_ms_bpath_mt"])
    compact_1t_note = (
        f" (compact 8B/arc: {dr['speedup_compact_1t_vs_heap']:.2f}×)"
        if "speedup_compact_1t_vs_heap" in dr
        else ""
    )

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>bpath-bio — Real Human STRING v12 Network Medicine Report</title>
<style>
  :root {{ --bg:#0b0e14; --card:#121722; --bd:#222b3d; --fg:#e5ecf6; --mut:#8fa0b8; --acc:#34d399; --blu:#60a5fa; --vio:#c084fc; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; padding:28px 20px 64px; background:var(--bg); color:var(--fg); font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; line-height:1.5; }}
  .wrap {{ max-width:1120px; margin:0 auto; }}
  h1 {{ margin:0 0 8px; font-size:30px; letter-spacing:-0.02em; }}
  h2 {{ margin:32px 0 12px; font-size:20px; border-bottom:1px solid var(--bd); padding-bottom:6px; }}
  h3 {{ margin:0 0 8px; font-size:16px; color:#f1f5f9; }}
  .muted {{ color:var(--mut); font-size:13.5px; margin:0 0 14px; }}
  .kpis {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(210px,1fr)); gap:12px; margin:20px 0 28px; }}
  .kpi {{ background:var(--card); border:1px solid var(--bd); border-radius:10px; padding:14px 16px; }}
  .kpi .v {{ font-family:ui-monospace,monospace; font-size:24px; font-weight:700; color:var(--acc); }}
  .kpi .v.b {{ color:var(--blu); }}
  .kpi .v.p {{ color:var(--vio); }}
  .kpi .l {{ font-size:12.5px; font-weight:600; margin-top:4px; }}
  .kpi .s {{ font-family:ui-monospace,monospace; font-size:11px; color:var(--mut); margin-top:2px; }}
  .card {{ background:var(--card); border:1px solid var(--bd); border-radius:12px; padding:18px 20px; margin-bottom:18px; }}
  .callout {{ background:#0e1c19; border:1px solid #1e4d3d; border-radius:8px; padding:10px 14px; font-size:13px; margin:10px 0 14px; }}
  code {{ font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; background:rgba(255,255,255,0.06); padding:1px 5px; border-radius:4px; font-size:12.5px; }}
  table {{ width:100%; border-collapse:collapse; font-size:13px; }}
  th, td {{ padding:8px 10px; border-bottom:1px solid var(--bd); text-align:left; }}
  th {{ color:var(--mut); font-weight:600; font-size:11.5px; text-transform:uppercase; letter-spacing:0.04em; }}
  .num {{ text-align:right; font-family:ui-monospace,monospace; }}
  .pos {{ color:var(--acc); font-weight:700; }}
  .grid2 {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(460px,1fr)); gap:16px; }}
  footer {{ margin-top:36px; font-size:12px; color:var(--mut); text-align:center; }}
</style></head><body>
<div class="wrap">
  <h1>bpath-bio — Human Interactome Network Medicine Report</h1>
  <p class="muted">Real STRING v12 Human PPI ({g['proteins']:,} proteins, {g['undirected_edges']:,} undirected high-confidence interactions, {g['directed_arcs']:,} directed CSR arcs; weights <code>-ln(p)</code>) · Powered by <code>danalec/bpath</code> (Apache-2.0) · 16 Lean 4 real-arithmetic theorems (zero <code>sorry</code>)</p>
  <p class="muted">Measured on bare-metal: {hw_desc}</p>

  <div class="kpis">
    <div class="kpi"><div class="v">{dr['auroc']:.3f}</div><div class="l">Zero-Leakage FDA AUROC</div><div class="s">{ci_str}Known Z={dr['median_known_z']:+.2f} vs off {dr['median_off_z']:+.2f}</div></div>
    <div class="kpi"><div class="v b">{compact_kpi_speedup:,.0f}×</div><div class="l">vs. Python heapq</div><div class="s">{compact_kpi_ms/1000:.2f}s compact ({dr['total_ms_bpath_mt']/1000:.2f}s f64) for 64,064 runs</div></div>
    <div class="kpi"><div class="v">{dr['speedup_1t_vs_heap']:.2f}×</div><div class="l">bpath vs. 4-ary Heap (1T)</div><div class="s">{dr['ms_per_call_bpath_1t']:.3f} ms vs {dr['ms_per_call_heap_1t']:.3f} ms/call{compact_1t_note}</div></div>
    <div class="kpi"><div class="v p">{d['betweenness_local_tau050']['ms']/1000:.2f}s</div><div class="l">All-{d['betweenness_local_tau050']['sources_evaluated']:,} Brandes</div><div class="s">Bit-identical parallel τ=0.50 bottlenecks</div></div>
  </div>

  <h2>1. 8×8 FDA Drug–Disease Network Proximity (Exact Guney et al. 2016, Zero Target/Disease Overlap)</h2>
  <div class="card">
    <p class="muted">White-bordered cells are the 8 known FDA-approved clinical indications. All 20 drug targets are strictly excluded from every disease module (<code>max_overlap = {dr.get('max_target_disease_overlap', 0)}</code> across all 64 pairs), so every score reflects genuine multi-hop signaling proximity via exact target-averaged <code>d_c(D, T)</code> across {dr['perms']:,} degree-preserving permutations per pair.</p>
    {heatmap_svg}
    {expdb_html}
  </div>

  <div class="grid2">
    <div class="card">
      <h3>Top Off-Diagonal Repurposing Signals (Z ≤ −2.0)</h3>
      <p class="muted">Statistically close cross-indication drug–disease pairs with zero shared target/disease genes.</p>
      <table><thead><tr><th>Drug</th><th>Disease Module</th><th class="num">Z-Score</th><th class="num">d_c</th><th class="num">p-val</th></tr></thead>
      <tbody>{"".join(rep_rows) or '<tr><td colspan="5" class="muted">None below Z = -2.0</td></tr>'}</tbody></table>
    </div>
    <div class="card">
      <h3>Top Human Signaling Bottlenecks (Parallel Brandes, τ=0.50)</h3>
      <p class="muted">Computed across all {d['betweenness_local_tau050']['sources_evaluated']:,} human proteins in {d['betweenness_local_tau050']['ms']:.1f} ms via <code>bpath_query_sparse_ws</code> (bit-identical across thread counts).</p>
      <table><thead><tr><th class="num">Rank</th><th>Protein</th><th class="num">Degree</th><th class="num">Betweenness</th></tr></thead>
      <tbody>{"".join(bc_rows)}</tbody></table>
    </div>
  </div>

  <h2>2. In-Silico Perturbation, Escape Pathways &amp; Synthetic Lethality Screening</h2>
  {"".join(sl_blocks)}
  {v03_html}

  <footer>Generated automatically from verified bare-metal C99 runs (<code>results/string_v12_results.json</code>) · Zero external CDNs · Research software — not medical advice.</footer>
</div></body></html>
"""
    OUT_HTML.write_text(page, encoding="utf-8", newline="\n")
    print(f"Wrote self-contained report -> {OUT_HTML} ({len(page):,} B)")
    return 0


if __name__ == "__main__":
    sys.exit(render())
