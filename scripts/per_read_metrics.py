#!/usr/bin/env python3
import argparse
import pysam
import math

def mean_quality(quals):
    if quals is None or len(quals) == 0:
        return float("nan")
    return sum(quals) / len(quals)

def clamp01(x):
    if x != x:  # NaN
        return float("nan")
    return max(0.0, min(1.0, x))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--out", required=True)

    ap.add_argument("--score-mapq-cap", type=float, default=60)
    ap.add_argument("--score-baseq-cap", type=float, default=40)
    ap.add_argument("--w-mapq", type=float, default=0.35)
    ap.add_argument("--w-baseq", type=float, default=0.25)
    ap.add_argument("--w-identity", type=float, default=0.30)
    ap.add_argument("--w-alnfrac", type=float, default=0.10)

    ap.add_argument("--include-secondary", default="false")
    ap.add_argument("--include-supplementary", default="false")

    args = ap.parse_args()

    include_secondary = str(args.include_secondary).lower() == "true"
    include_supp = str(args.include_supplementary).lower() == "true"

    header = [
        "read_id",
        "ref",
        "ref_start_0based",
        "ref_end_0based_excl",
        "mapq",
        "read_len",
        "aligned_len",
        "matches",
        "mismatches",
        "ins_bases",
        "del_bases",
        "mean_baseq",
        "identity_eqx",
        "aln_frac",
        "score_0_1",
    ]

    with pysam.AlignmentFile(args.bam, "rb") as bam, open(args.out, "w") as out:
        out.write("\t".join(header) + "\n")

        for r in bam.fetch(until_eof=True):
            if r.is_unmapped:
                continue
            if (r.is_secondary and not include_secondary) or (r.is_supplementary and not include_supp):
                continue

            read_id = r.query_name
            ref = r.reference_name
            ref_start = r.reference_start
            ref_end = r.reference_end

            mapq = r.mapping_quality
            read_len = r.query_length if r.query_length is not None else 0

            # If minimap2 is run with --eqx, cigar uses '=' (7) and 'X' (8)
            matches = 0
            mismatches = 0
            ins_bases = 0
            del_bases = 0
            aligned_len = 0

            if r.cigartuples is not None:
                for op, length in r.cigartuples:
                    # 7 '=' match, 8 'X' mismatch, 1 'I', 2 'D', 0 'M'
                    if op == 7:
                        matches += length
                        aligned_len += length
                    elif op == 8:
                        mismatches += length
                        aligned_len += length
                    elif op == 1:
                        ins_bases += length
                    elif op == 2:
                        del_bases += length
                    elif op == 0:
                        # In case '='/'X' not present for some reason, treat 'M' as aligned
                        aligned_len += length

            mean_bq = mean_quality(r.query_qualities)

            denom = (matches + mismatches)
            identity = (matches / denom) if denom > 0 else float("nan")
            aln_frac = (denom / read_len) if read_len > 0 else float("nan")

            mapq_norm = clamp01(mapq / args.score_mapq_cap) if args.score_mapq_cap > 0 else float("nan")
            baseq_norm = clamp01(mean_bq / args.score_baseq_cap) if args.score_baseq_cap > 0 else float("nan")
            ident_norm = clamp01(identity)
            alnfrac_norm = clamp01(aln_frac)

            # Weighted score
            wsum = args.w_mapq + args.w_baseq + args.w_identity + args.w_alnfrac
            if wsum <= 0:
                score = float("nan")
            else:
                score = (
                    args.w_mapq * (0 if mapq_norm != mapq_norm else mapq_norm) +
                    args.w_baseq * (0 if baseq_norm != baseq_norm else baseq_norm) +
                    args.w_identity * (0 if ident_norm != ident_norm else ident_norm) +
                    args.w_alnfrac * (0 if alnfrac_norm != alnfrac_norm else alnfrac_norm)
                ) / wsum
                score = clamp01(score)

            row = [
                read_id,
                ref,
                str(ref_start),
                str(ref_end),
                str(mapq),
                str(read_len),
                str(aligned_len),
                str(matches),
                str(mismatches),
                str(ins_bases),
                str(del_bases),
                ("NA" if mean_bq != mean_bq else f"{mean_bq:.3f}"),
                ("NA" if identity != identity else f"{identity:.4f}"),
                ("NA" if aln_frac != aln_frac else f"{aln_frac:.4f}"),
                ("NA" if score != score else f"{score:.4f}"),
            ]
            out.write("\t".join(row) + "\n")

if __name__ == "__main__":
    main()
