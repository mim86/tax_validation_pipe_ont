#!/usr/bin/env python3
import argparse
import gzip
import os
from pathlib import Path

def filter_one(in_path: Path, out_path: Path) -> tuple[int, int]:
    """
    Keeps only lines where depth (3rd column) > 0.
    Returns (kept_lines, total_lines).
    """
    kept = 0
    total = 0

    out_path.parent.mkdir(parents=True, exist_ok=True)

    with gzip.open(in_path, "rt") as fin, gzip.open(out_path, "wt") as fout:
        for line in fin:
            total += 1
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            try:
                depth = int(parts[2])
            except ValueError:
                continue
            if depth > 0:
                fout.write(line + "\n")
                kept += 1

    return kept, total


def main():
    ap = argparse.ArgumentParser(
        description="Filter samtools depth output (.tsv.gz) to keep only positions with depth > 0, across all runs/samples."
    )
    ap.add_argument("--results-root", default="results", help="Root results folder (default: results)")
    ap.add_argument("--input-name", default="depth.tsv.gz", help="Input filename to look for (default: depth.tsv.gz)")
    ap.add_argument("--output-name", default="depth_nonzero.tsv.gz", help="Output filename (default: depth_nonzero.tsv.gz)")
    ap.add_argument("--inplace", action="store_true",
                    help="Replace input files in-place (writes temp then overwrites). Output-name ignored.")
    args = ap.parse_args()

    root = Path(args.results_root)
    if not root.exists():
        raise SystemExit(f"ERROR: results root not found: {root}")

    depth_files = list(root.rglob(args.input_name))
    if not depth_files:
        raise SystemExit(f"ERROR: No files named '{args.input_name}' found under {root}")

    n_ok = 0
    for in_path in sorted(depth_files):
        if args.inplace:
            tmp_out = in_path.with_suffix(in_path.suffix + ".tmp")  # depth.tsv.gz.tmp
            kept, total = filter_one(in_path, tmp_out)
            tmp_out.replace(in_path)  # overwrite original
            out_path = in_path
        else:
            out_path = in_path.with_name(args.output_name)
            kept, total = filter_one(in_path, out_path)

        n_ok += 1
        print(f"[OK] {in_path} -> {out_path} | kept {kept} / {total} lines")

    print(f"Done. Processed {n_ok} files.")

if __name__ == "__main__":
    main()
