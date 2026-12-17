#!/usr/bin/env python3
"""Download and convert the real STRING v12 Human PPI interactome (TaxID 9606).

Fetches public CC-BY-4.0 files from stringdb-downloads.org with SHA-256
verification:
  * 9606.protein.info.v12.0.txt.gz           (ENSP -> HGNC preferred name)
  * 9606.protein.links.v12.0.txt.gz          (combined_score links)
  * 9606.protein.links.detailed.v12.0.txt.gz (per-channel scores; optional,
    used when --channels is set to avoid text-mining circularity)

Filters to score >= min_score (default 700 = high confidence in STRING),
converts scores s in (0, 1000) to interaction weights p = min(0.999, s / 1000.0),
and writes a fast little-endian binary graph (BPBIO001 format) consumed directly
by bpath_bio_cli.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import pathlib
import struct
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "string_v12"

URLS = {
    "info": "https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
    "links": "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz",
    "detailed": "https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz",
}

# Known SHA-256 digests for STRING v12.0 Human (TaxID 9606) release files.
KNOWN_SHA256: dict[str, str] = {
    "9606.protein.info.v12.0.txt.gz": "144de4b0d98c6a7dfde6ddc2591cf88657f27b989eadff4f501450c3ed1f0f1c",
    "9606.protein.links.v12.0.txt.gz": "3e22f32572211aa341d5b4bd08d30c32e693e294603202120936872f87719d4f",
    "9606.protein.links.detailed.v12.0.txt.gz": "28a2ea3b22c964e691c0f2f934c5e3e397a4b0a12c833d8787fa02b7847b91b6",
}

DETAILED_CHANNELS = (
    "neighborhood",
    "fusion",
    "cooccurence",
    "coexpression",
    "experimental",
    "database",
    "textmining",
)

# Official STRING prior probability used to combine independent evidence channels
# (von Mering et al., NAR 2005; Szklarczyk et al., NAR 2023).
STRING_PRIOR = 0.041


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_checksum(path: pathlib.Path, skip_verify: bool = False) -> str:
    digest = sha256_file(path)
    expected = KNOWN_SHA256.get(path.name)
    if expected and not skip_verify and digest != expected:
        raise SystemExit(
            f"SHA-256 mismatch for {path.name}!\n"
            f"  expected: {expected}\n"
            f"  actual:   {digest}\n"
            f"Delete the file and re-download, or pass --skip-sha256 if using a mirror."
        )
    return digest


def download(url: str, dest: pathlib.Path, skip_verify: bool = False) -> str:
    if dest.exists() and dest.stat().st_size > 1000:
        digest = verify_checksum(dest, skip_verify=skip_verify)
        print(f"cached: {dest.name} ({dest.stat().st_size:,} B, sha256={digest[:12]}...)")
        return digest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"downloading {url} -> {dest.name} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "bpath-bio/0.2"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, "wb") as out:
        total = 0
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
            total += len(chunk)
    tmp.replace(dest)
    digest = verify_checksum(dest, skip_verify=skip_verify)
    print(f"saved: {dest.name} ({total:,} B, sha256={digest[:12]}...)")
    return digest


def combine_string_channels(raw_scores: list[int]) -> int:
    """Combine selected STRING v12 channel scores (each in 0..1000) using the
    official STRING prior-corrected noisy-OR formula."""
    p = STRING_PRIOR
    inv_one_minus_p = 1.0 / (1.0 - p)
    prod_not = 1.0
    any_pos = False
    for sc in raw_scores:
        if sc <= 0:
            continue
        any_pos = True
        s = min(0.999, sc / 1000.0)
        s_nop = (s - p) * inv_one_minus_p
        if s_nop > 0.0:
            prod_not *= 1.0 - s_nop
    if not any_pos:
        return 0
    comb = 1.0 - (1.0 - p) * prod_not
    return min(999, max(0, round(comb * 1000.0)))


def build_binary(
    info_gz: pathlib.Path,
    links_gz: pathlib.Path,
    out_bin: pathlib.Path,
    min_score: int,
    channels: list[str] | None = None,
) -> None:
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
        hdr = f.readline().split()
        chan_cols: list[int] | None = None
        if channels is not None:
            col_map = {name: i for i, name in enumerate(hdr)}
            chan_cols = []
            for ch in channels:
                if ch not in col_map:
                    raise SystemExit(
                        f"Channel '{ch}' not found in header {hdr}; "
                        f"valid channels: {', '.join(DETAILED_CHANNELS)}"
                    )
                chan_cols.append(col_map[ch])

        for line in f:
            total_rows += 1
            parts = line.split()
            if chan_cols is None:
                if len(parts) < 3:
                    continue
                score = int(parts[2])
            else:
                if len(parts) <= max(chan_cols):
                    continue
                score = combine_string_channels([int(parts[c]) for c in chan_cols])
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
        # Cap at 0.999 so -ln(p) > 0 strictly (required for Brandes DAG acyclicity)
        probs.append(min(0.999, sc / 1000.0))

    out_bin.parent.mkdir(parents=True, exist_ok=True)
    # flags: bit 0 = has_names, bit 1 = undirected (loader expands to 2*m directed CSR arcs)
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

    chan_desc = f"channels={','.join(channels)}" if channels else "combined_score"
    print(
        f"parsed {total_rows:,} STRING links ({chan_desc}, min_score={min_score}) -> "
        f"{n:,} human proteins, {m:,} undirected edges ({2*m:,} directed CSR arcs) -> {out_bin}"
    )


def main() -> int:
    ap = argparse.ArgumentParser(description="Fetch & compile STRING v12 Human PPI")
    ap.add_argument(
        "--min-score",
        type=int,
        default=700,
        help="STRING score threshold in 0..999 (default: 700)",
    )
    ap.add_argument(
        "--channels",
        type=str,
        default="",
        help=(
            "Comma-separated STRING detailed evidence channels to combine "
            "(e.g. 'experimental,database' to exclude text-mining circularity). "
            "Empty uses STRING combined_score."
        ),
    )
    ap.add_argument(
        "--out",
        type=pathlib.Path,
        default=None,
        help="Optional explicit output .bin path",
    )
    ap.add_argument(
        "--skip-sha256",
        action="store_true",
        help="Skip SHA-256 verification of downloaded STRING files",
    )
    args = ap.parse_args()

    channels: list[str] | None = None
    if args.channels.strip():
        channels = [c.strip() for c in args.channels.split(",") if c.strip()]
        invalid = [c for c in channels if c not in DETAILED_CHANNELS]
        if invalid:
            raise SystemExit(
                f"Unknown STRING channels: {invalid}. Valid: {', '.join(DETAILED_CHANNELS)}"
            )

    info_gz = DATA_DIR / "9606.protein.info.v12.0.txt.gz"
    download(URLS["info"], info_gz, skip_verify=args.skip_sha256)

    if channels is None:
        links_gz = DATA_DIR / "9606.protein.links.v12.0.txt.gz"
        download(URLS["links"], links_gz, skip_verify=args.skip_sha256)
        default_out = DATA_DIR / f"human_string_v12_s{args.min_score}.bin"
    else:
        links_gz = DATA_DIR / "9606.protein.links.detailed.v12.0.txt.gz"
        download(URLS["detailed"], links_gz, skip_verify=args.skip_sha256)
        tag = "_".join(channels)
        default_out = DATA_DIR / f"human_string_v12_{tag}_s{args.min_score}.bin"

    out_bin = args.out if args.out is not None else default_out
    build_binary(info_gz, links_gz, out_bin, args.min_score, channels=channels)
    return 0


if __name__ == "__main__":
    sys.exit(main())
