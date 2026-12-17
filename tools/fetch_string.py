#!/usr/bin/env python3
"""Download and convert the real STRING v12 Human PPI interactome (TaxID 9606).

Fetches public CC-BY-4.0 files from stringdb-downloads.org:
  * 9606.protein.info.v12.0.txt.gz   (~1.97 MB, ENSP -> HGNC preferred name)
  * 9606.protein.links.v12.0.txt.gz  (~83.2 MB, ~13.7M scored protein links)

Filters to combined_score >= min_score (default 700 = high confidence in STRING),
converts scores s in (0, 1000) to interaction probabilities p = s / 1000.0, and
writes a fast binary graph (BPBIO001 format) consumed directly by bpath_bio_cli.
"""

from __future__ import annotations

import argparse
import gzip
import pathlib
import struct
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "string_v12"

URLS = {
    "info": "https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
    "links": "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz",
}


def download(url: str, dest: pathlib.Path) -> None:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"cached: {dest.name} ({dest.stat().st_size:,} B)")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"downloading {url} -> {dest.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "bpath-bio/0.1"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        total = 0
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
            total += len(chunk)
    tmp.replace(dest)
    print(f"saved: {dest.name} ({total:,} B)")


def build_binary(info_gz: pathlib.Path, links_gz: pathlib.Path, out_bin: pathlib.Path, min_score: int) -> None:
    ensp_to_sym: dict[str, str] = {}
    with gzip.open(info_gz, "rt", encoding="utf-8") as f:
        header = f.readline()
        assert header.startswith("#string_protein_id") or "protein" in header.lower()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                ensp_to_sym[parts[0]] = parts[1].strip()

    sym_to_id: dict[str, int] = {}
    id_to_sym: list[str] = []

    def get_id(sym: str) -> int:
        idx = sym_to_id.get(sym)
        if idx is None:
            idx = len(id_to_sym)
            sym_to_id[sym] = idx
            id_to_sym.append(sym)
        return idx

    # STRING links file lists both (A, B) and (B, A); keep canonical u < v
    # and mark undirected=1 in the binary header (flags bit 1).
    best_score: dict[tuple[int, int], int] = {}
    total_rows = 0
    with gzip.open(links_gz, "rt", encoding="utf-8") as f:
        _hdr = f.readline()
        for line in f:
            total_rows += 1
            parts = line.split()
            if len(parts) < 3:
                continue
            score = int(parts[2])
            if score < min_score:
                continue
            s1 = ensp_to_sym.get(parts[0], parts[0])
            s2 = ensp_to_sym.get(parts[1], parts[1])
            if s1 == s2:
                continue
            u = get_id(s1)
            v = get_id(s2)
            if u > v:
                u, v = v, u
            prev = best_score.get((u, v))
            if prev is None or score > prev:
                best_score[(u, v)] = score

    n = len(id_to_sym)
    m = len(best_score)
    us = []
    vs = []
    probs = []
    for (u, v), sc in best_score.items():
        us.append(u)
        vs.append(v)
        # Cap at 0.999 so -ln(p) > 0 strictly (STRING max is 999 anyway)
        probs.append(min(0.999, sc / 1000.0))

    out_bin.parent.mkdir(parents=True, exist_ok=True)
    # flags: bit 0 = has_names, bit 1 = undirected (loader expands to 2*m directed CSR edges)
    flags = 3
    with open(out_bin, "wb") as f:
        f.write(b"BPBIO001")
        f.write(struct.pack("<IQI", n, m, flags))
        if m > 0:
            f.write(struct.pack(f"<{m}I", *us))
            f.write(struct.pack(f"<{m}I", *vs))
            f.write(struct.pack(f"<{m}d", *probs))
        for sym in id_to_sym:
            b = sym.encode("utf-8")
            f.write(struct.pack("<H", len(b)))
            f.write(b)

    print(
        f"parsed {total_rows:,} STRING links (min_score={min_score}) -> "
        f"{n:,} human proteins, {m:,} undirected edges ({2*m:,} directed CSR arcs) -> {out_bin}"
    )


def main() -> int:
    ap = argparse.ArgumentParser(description="Fetch & compile STRING v12 Human PPI")
    ap.add_argument("--min-score", type=int, default=700, help="STRING combined_score threshold (default: 700)")
    args = ap.parse_args()

    info_gz = DATA_DIR / "9606.protein.info.v12.0.txt.gz"
    links_gz = DATA_DIR / "9606.protein.links.v12.0.txt.gz"
    out_bin = DATA_DIR / f"human_string_v12_s{args.min_score}.bin"

    download(URLS["info"], info_gz)
    download(URLS["links"], links_gz)
    build_binary(info_gz, links_gz, out_bin, args.min_score)
    return 0


if __name__ == "__main__":
    sys.exit(main())
