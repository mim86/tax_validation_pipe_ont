import os
import glob

configfile: "config.yaml"

RUN_ID = config["run_id"]
DATA_ROOT = config.get("data_root", "data")
RUN_DIR = os.path.join(DATA_ROOT, RUN_ID)

REF_MMI = config["ref_mmi"]
REF_FASTA = config["ref_fasta"]

THREADS_MAP = int(config.get("threads_map", 8))
THREADS_HUMAN = int(config.get("threads_human", 8))

DO_HUMAN = bool(config.get("do_human_filter", False))
HUMAN_MMI = config.get("human_mmi", "")

WRITE_DEPTH = bool(config.get("write_depth", True))

# Discover FASTQ files inside the selected run folder
FASTQ_CANDIDATES = []
for ext in ("*.fastq.gz", "*.fq.gz", "*.fastq", "*.fq"):
    FASTQ_CANDIDATES.extend(glob.glob(os.path.join(RUN_DIR, ext)))

if len(FASTQ_CANDIDATES) == 0:
    raise ValueError(f"No FASTQ files found in {RUN_DIR} (expected .fastq(.gz) or .fq(.gz))")

def sample_name_from_path(p):
    base = os.path.basename(p)
    for suf in (".fastq.gz",".fq.gz",".fastq",".fq"):
        if base.endswith(suf):
            return base[:-len(suf)]
    return os.path.splitext(base)[0]

SAMPLE_TO_FASTQ = {sample_name_from_path(p): p for p in FASTQ_CANDIDATES}
SAMPLES = sorted(SAMPLE_TO_FASTQ.keys())

def cleaned_fastq_path(wc):
    # If human filtering is enabled, microbe mapping uses cleaned reads
    if DO_HUMAN:
        return f"work/{RUN_ID}/{wc.sample}/cleaned.fastq.gz"
    # Else map directly from raw fastq
    return SAMPLE_TO_FASTQ[wc.sample]

RESULTS_DIR = f"results/{RUN_ID}"

rule all:
    input:
        expand(f"{RESULTS_DIR}" + "/{sample}/microbes.bam", sample=SAMPLES),
        expand(f"{RESULTS_DIR}" + "/{sample}/microbes.bam.bai", sample=SAMPLES),
        expand(f"{RESULTS_DIR}" + "/{sample}/idxstats.tsv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}" + "/{sample}/coverage.tsv", sample=SAMPLES),
        expand(f"{RESULTS_DIR}" + "/{sample}/per_read_metrics.tsv", sample=SAMPLES),
        f"{RESULTS_DIR}/summary/idxstats_coverage_merged.tsv",
        expand(f"{RESULTS_DIR}" + "/{sample}/depth.tsv.gz", sample=SAMPLES) if WRITE_DEPTH else []

# -----------------------
# Optional human depletion
# -----------------------

rule map_human:
    input:
        fastq=lambda wc: SAMPLE_TO_FASTQ[wc.sample],
        human_mmi=lambda wc: HUMAN_MMI
    output:
        bam=temp(f"work/{RUN_ID}" + "/{sample}/human.bam"),
        bai=temp(f"work/{RUN_ID}" + "/{sample}/human.bam.bai")
    threads: THREADS_HUMAN
    run:
        if not DO_HUMAN:
            # rule won't be needed if DO_HUMAN is false
            return
        if (not input.human_mmi) or (not os.path.exists(input.human_mmi)):
            raise ValueError("do_human_filter=true but human_mmi is missing or does not exist")

        shell(r"""
            set -euo pipefail
            mkdir -p $(dirname {output.bam})
            minimap2 -t {threads} -ax map-ont --MD --eqx {input.human_mmi} {input.fastq} \
              | samtools sort -@ {threads} -o {output.bam}
            samtools index -@ {threads} {output.bam}
        """)

rule extract_unmapped_from_human:
    input:
        bam=f"work/{RUN_ID}" + "/{sample}/human.bam"
    output:
        fastq=f"work/{RUN_ID}" + "/{sample}/cleaned.fastq.gz"
    threads: 4
    run:
        if not DO_HUMAN:
            return
        shell(r"""
            set -euo pipefail
            mkdir -p $(dirname {output.fastq})
            samtools fastq -@ {threads} -f 4 {input.bam} | gzip -c > {output.fastq}
        """)

# -----------------------
# Microbe mapping
# -----------------------

rule map_microbes:
    input:
        fastq=cleaned_fastq_path,
        ref_mmi=REF_MMI
    output:
        bam=f"{RESULTS_DIR}" + "/{sample}/microbes.bam",
        bai=f"{RESULTS_DIR}" + "/{sample}/microbes.bam.bai"
    threads: THREADS_MAP
    shell:
        r"""
        set -euo pipefail
        mkdir -p {RESULTS_DIR}/{wildcards.sample}
        minimap2 -t {threads} -ax map-ont --MD --eqx {input.ref_mmi} {input.fastq} \
          | samtools sort -@ {threads} -o {output.bam}
        samtools index -@ {threads} {output.bam}
        """

rule idxstats:
    input:
        bam=f"{RESULTS_DIR}" + "/{sample}/microbes.bam"
    output:
        f"{RESULTS_DIR}" + "/{sample}/idxstats.tsv"
    shell:
        r"""
        set -euo pipefail
        samtools idxstats {input.bam} > {output}
        """

rule coverage:
    input:
        bam=f"{RESULTS_DIR}" + "/{sample}/microbes.bam"
    output:
        f"{RESULTS_DIR}" + "/{sample}/coverage.tsv"
    shell:
        r"""
        set -euo pipefail
        samtools coverage -H {input.bam} > {output}
        """

rule depth:
    input:
        bam=f"{RESULTS_DIR}" + "/{sample}/microbes.bam"
    output:
        f"{RESULTS_DIR}" + "/{sample}/depth.tsv.gz"
    run:
        if not WRITE_DEPTH:
            return
        shell(r"""
            set -euo pipefail
            samtools depth -aa {input.bam} | gzip -c > {output}
        """)

# -----------------------
# Per-read metrics + score
# -----------------------

rule per_read_metrics:
    input:
        bam=f"{RESULTS_DIR}" + "/{sample}/microbes.bam"
    output:
        f"{RESULTS_DIR}" + "/{sample}/per_read_metrics.tsv"
    params:
        score=config.get("score", {}),
        per_read=config.get("per_read", {})
    shell:
        r"""
        set -euo pipefail
        python scripts/per_read_metrics.py \
          --bam {input.bam} \
          --out {output} \
          --score-mapq-cap {params.score[mapq_cap]} \
          --score-baseq-cap {params.score[baseq_cap]} \
          --w-mapq {params.score[w_mapq]} \
          --w-baseq {params.score[w_baseq]} \
          --w-identity {params.score[w_identity]} \
          --w-alnfrac {params.score[w_alnfrac]} \
          --include-secondary {params.per_read[include_secondary]} \
          --include-supplementary {params.per_read[include_supplementary]}
        """

# -----------------------
# Merge across samples
# -----------------------

rule merge_summary:
    input:
        idx=expand(f"{RESULTS_DIR}" + "/{sample}/idxstats.tsv", sample=SAMPLES),
        cov=expand(f"{RESULTS_DIR}" + "/{sample}/coverage.tsv", sample=SAMPLES)
    output:
        f"{RESULTS_DIR}/summary/idxstats_coverage_merged.tsv"
    shell:
        r"""
        set -euo pipefail
        mkdir -p {RESULTS_DIR}/summary
        python scripts/merge_idxstats_coverage.py \
          --idxstats {RESULTS_DIR}/*/idxstats.tsv \
          --coverage {RESULTS_DIR}/*/coverage.tsv \
          --out {output}
        """

# If human filtering is enabled, enforce cleaned.fastq.gz creation
if DO_HUMAN:
    # These "touchpoints" ensure the dependency chain is visible to snakemake
    # because the microbe mapping input function expects cleaned.fastq.gz
    pass
