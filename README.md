# ONT Minimap2 Validation Pipeline (Snakemake)

A small, general-purpose Snakemake pipeline to **validate taxonomic calls** (e.g., Kraken2/EPI2ME) by **mapping ONT reads** to a **curated reference database** with minimap2, then reporting:
- per-reference mapped read counts
- per-reference coverage/breadth summaries
- per-base depth
- per-read alignment metrics (identity/MAPQ/etc.)

Designed for **one FASTQ per sample** (ONT), and a relatively small reference DB (e.g., ~10–100 genomes).

---

## Project layout

```
project/
  Snakefile
  config.yaml
  env.yaml
  scripts/
    per_read_metrics.py
    merge_idxstats_coverage.py
    filter_depth_nonzero.py
  ref_db/
    microbes.mmi
    microbes.fasta
  data/
    run1/
      sampleA.fastq.gz
      sampleB.fastq.gz
    run2/
      ...
```

- **Inputs**: `data/{run_id}/*.fastq(.gz)` (or `.fq(.gz)`), one file per sample.
- **Reference DB** (pre-built):
  - `ref_db/microbes.mmi` (minimap2 index)
  - `ref_db/microbes.fasta` (FASTA used to build the index)

---

## Environment (single mamba env)

This pipeline is meant to run in **one mamba-built conda environment** that includes Snakemake + all tools (no per-rule conda envs).

Create and activate:

```bash
mamba env create -f env.yaml
mamba activate ont_minimap_validate
```

Then run:

```bash
snakemake -j 16
```

---

## Configuration (`config.yaml`)

Key settings:

```yaml
run_id: "run1"
data_root: "data"

ref_mmi: "ref_db/microbes.mmi"
ref_fasta: "ref_db/microbes.fasta"

threads_map: 16

# Optional: human depletion (off by default to match workflows that don't filter first)
do_human_filter: false
human_mmi: "ref_db/human.mmi"   # only used if do_human_filter: true

# Optional: per-base depth output (can be large before filtering)
write_depth: true
```

Outputs go to:

```
results/{run_id}/{sample}/...
results/{run_id}/summary/...
```

---

## Outputs: what they are

### 1) `idxstats.tsv` (no header)
Path: `results/{run_id}/{sample}/idxstats.tsv`  
Produced by: `samtools idxstats`

One line per reference. Columns:
1. **Reference ID** (e.g., `NC_003098.1`)
2. **Reference length** (bp)
3. **Mapped reads** (count of reads mapped to that reference)
4. **Idxstats “unmapped” field** (not very informative for single-end ONT, but present)

Use: quick “who has any signal?” table (Column 3 is the key).

---

### 2) `coverage.tsv` (no header)
Path: `results/{run_id}/{sample}/coverage.tsv`  
Produced by: `samtools coverage`

One line per reference. Columns:
1. **Reference ID**
2. **Start position** (typically 1)
3. **End position** (≈ reference length)
4. **Number of reads contributing** (`numreads`)
5. **Covered bases** (`covbases`, positions with depth ≥ 1)
6. **Breadth / fraction covered** (`coverage`, 0–1)
7. **Mean depth**
8. **Mean base quality** (mean baseQ of contributing reads)
9. **Mean mapping quality** (mean MAPQ of contributing reads)

Use: strongest genome-level evidence (breadth + MAPQ + read count).

---

### 3) `depth.tsv.gz` (optional, can be large)
Path: `results/{run_id}/{sample}/depth.tsv.gz`  
Produced by: `samtools depth -aa`

Per-base depth. Each line:
- Column 1: reference ID
- Column 2: position
- Column 3: depth

Use: identify *where* reads map along the genome (broad vs localized spikes).

---

### 4) `per_read_metrics.tsv` (has header)
Path: `results/{run_id}/{sample}/per_read_metrics.tsv`

Per-alignment, per-read metrics against a reference:
- `read_id`, `ref`, `ref_start_0based`, `ref_end_0based_excl`
- `mapq`, `read_len`, `aligned_len`
- `matches`, `mismatches`, `ins_bases`, `del_bases`
- `mean_baseq`, `identity_eqx`, `aln_frac`
- `score_0_1` (a **reported** convenience score; not used for filtering)

Use: inspect alignment credibility (identity/alignment fraction/MAPQ distributions).

---

### 5) `summary/idxstats_coverage_merged.tsv`
Path: `results/{run_id}/summary/idxstats_coverage_merged.tsv`

Merged, run-level table combining idxstats + coverage for all samples/references.  
Use: the main “comparison table” when validating Kraken2 calls.

---

## Post-processing: shrink depth output to only non-zero positions

`depth.tsv.gz` includes **zero-coverage positions** (because `-aa`). This can be large and noisy.  
To keep only informative positions (depth > 0), run:

```bash
python scripts/filter_depth_nonzero.py --results-root results
```

This creates, per sample:

- `depth.tsv.gz` (original)
- `depth_nonzero.tsv.gz` (only positions with depth > 0)

Optionally overwrite in-place (use carefully):

```bash
python scripts/filter_depth_nonzero.py --results-root results --inplace
```

---

## Notes / practical interpretation

- `idxstats.tsv` answers **“how many reads map to each reference?”**
- `coverage.tsv` answers **“are reads spread across the genome (breadth), and are mappings high quality (MAPQ)?”**
- `depth_nonzero.tsv.gz` helps confirm **“is coverage broad or just a tiny region?”**
- `per_read_metrics.tsv` helps decide **“do the mapped reads look real (identity/aln_frac/MAPQ)?”**

This pipeline does **not** automatically filter results; it focuses on reporting evidence for validation.
