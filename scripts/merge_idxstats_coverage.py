#!/usr/bin/env python3
import argparse
import glob
import os
import pandas as pd

COV_COLS = [
    "ref",
    "startpos",
    "endpos",
    "numreads",
    "covbases",
    "coverage",
    "meandepth",
    "meanbaseq",
    "meanmapq",
]

def infer_sample_and_run(path: str):
    # expected: results/<run>/<sample>/<file>
    p = path.replace("\\", "/").split("/")
    if "results" in p:
        i = p.index("results")
        if len(p) > i + 3:
            run = p[i + 1]
            sample = p[i + 2]
            return run, sample
    return None, os.path.basename(os.path.dirname(path))

def read_coverage(path: str) -> pd.DataFrame:
    """
    Supports:
      1) header present (samtools coverage -H): '#rname' or 'rname'
      2) no header (plain samtools coverage output)
    """
    # Peek first line to decide if it looks like a header
    with open(path, "r") as fh:
        first = fh.readline().strip()

    # If samtools coverage -H, first char is often '#'
    if first.startswith("#"):
        df = pd.read_csv(path, sep="\t")
        if "#rname" in df.columns:
            df = df.rename(columns={"#rname": "ref"})
        elif "rname" in df.columns:
            df = df.rename(columns={"rname": "ref"})
        elif "ref" not in df.columns:
            raise ValueError(f"Headered coverage file {path} has unexpected columns: {list(df.columns)}")
        return df

    # If no header: enforce the expected 9 columns
    df = pd.read_csv(path, sep="\t", header=None, names=COV_COLS)
    # Basic sanity check: must have exactly these columns
    if df.shape[1] != len(COV_COLS):
        raise ValueError(
            f"Coverage file {path} has {df.shape[1]} columns; expected {len(COV_COLS)}. "
            f"First line was: {first}"
        )
    return df

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--idxstats", nargs="+", required=True)
    ap.add_argument("--coverage", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    idx_files = []
    for pat in args.idxstats:
        idx_files.extend(glob.glob(pat))
    cov_files = []
    for pat in args.coverage:
        cov_files.extend(glob.glob(pat))

    if not idx_files and not cov_files:
        raise SystemExit("No idxstats/coverage files matched the provided patterns.")

    # idxstats
    idx_rows = []
    for f in sorted(idx_files):
        run, sample = infer_sample_and_run(f)
        df = pd.read_csv(
            f, sep="\t", header=None,
            names=["ref", "ref_len", "mapped_reads", "unmapped_reads"]
        )
        df.insert(0, "sample", sample)
        if run is not None:
            df.insert(0, "run_id", run)
        idx_rows.append(df)
    idx = pd.concat(idx_rows, ignore_index=True) if idx_rows else pd.DataFrame()

    # coverage
    cov_rows = []
    for f in sorted(cov_files):
        run, sample = infer_sample_and_run(f)
        df = read_coverage(f)
        df.insert(0, "sample", sample)
        if run is not None:
            df.insert(0, "run_id", run)
        cov_rows.append(df)
    cov = pd.concat(cov_rows, ignore_index=True) if cov_rows else pd.DataFrame()

    # merge
    if idx.empty:
        out = cov
    elif cov.empty:
        out = idx
    else:
        keys = ["sample", "ref"]
        if "run_id" in idx.columns and "run_id" in cov.columns:
            keys = ["run_id", "sample", "ref"]
        out = pd.merge(idx, cov, how="left", on=keys)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)

if __name__ == "__main__":
    main()
