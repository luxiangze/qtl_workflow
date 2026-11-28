#!/usr/bin/env python
"""Count allele-specific RNA reads at parental SNP sites (eQTL-10cc872).

Single-pass per-chromosome coordinate sweep-line with binary search over sorted
SNP positions: one Snakemake job per sample, BAM opened once. Peak memory is
O(active sites spanned by overlapping reads) because sites behind the sweep are
flushed as integer counts as reference_start advances. Matches pysam's default
pileup filters (flag_filter=0x704, proper-pair, ignore_overlaps mate-overlap
quality adjustment, min_base_quality=13, NH==1, deduplicated by read name)
without pileup's max_depth cap.
"""
from __future__ import annotations

import argparse
import bisect
import time

import pandas as pd
import pysam

# Match pysam pileup default flag_filter: UNMAP | SECONDARY | QCFAIL | DUP
SKIP_FLAG = 0x4 | 0x100 | 0x200 | 0x400
MIN_BASE_QUALITY = 13


def args_parser() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Allele-specific read count at retrieved SNP positions."
    )
    parser.add_argument("-V", "--variant", required=True)
    parser.add_argument("-bam", "--bam", required=True)
    parser.add_argument("-O", "--output", required=True)
    return parser.parse_args()


def count_all_sites(bam_path: str, var_df: pd.DataFrame) -> tuple[list[int], list[int], list[int]]:
    c_col, p_col, a1_col, a2_col = var_df.columns[:4]
    n = len(var_df)
    by_chrom: dict[str, list[tuple[int, int, str, str]]] = {}
    for idx, (chrom, pos, a1, a2) in enumerate(
        zip(var_df[c_col], var_df[p_col], var_df[a1_col], var_df[a2_col])
    ):
        by_chrom.setdefault(str(chrom), []).append((int(pos) - 1, idx, str(a1), str(a2)))
    for entries in by_chrom.values():
        entries.sort(key=lambda item: item[0])

    counts1 = [0] * n
    counts2 = [0] * n
    counts_other = [0] * n

    with pysam.AlignmentFile(bam_path, "rb") as bam_handle:
        for chrom, entries in by_chrom.items():
            positions = [item[0] for item in entries]
            n_pos = len(positions)
            active: dict[int, dict[str, tuple[str, int]]] = {}
            flush_k = 0
            prev_rstart = -1

            def flush_site(site_k: int) -> None:
                reads = active.pop(site_k, None)
                if not reads:
                    return
                _, idx, alt1, alt2 = entries[site_k]
                c1 = c2 = co = 0
                for base, qual in reads.values():
                    if qual < MIN_BASE_QUALITY:
                        continue
                    if base == alt1:
                        c1 += 1
                    elif base == alt2:
                        c2 += 1
                    else:
                        co += 1
                counts1[idx] = c1
                counts2[idx] = c2
                counts_other[idx] = co

            for aln in bam_handle.fetch(chrom):
                if aln.flag & SKIP_FLAG:
                    continue
                rstart = aln.reference_start
                rend = aln.reference_end
                if rstart < 0 or rend is None:
                    continue
                if rstart < prev_rstart:
                    raise ValueError(
                        f"BAM {bam_path} is not coordinate-sorted on {chrom}: "
                        f"{rstart} < {prev_rstart}"
                    )
                prev_rstart = rstart

                while flush_k < n_pos and positions[flush_k] < rstart:
                    flush_site(flush_k)
                    flush_k += 1

                if flush_k >= n_pos:
                    break
                if aln.is_paired and not aln.is_proper_pair:
                    continue
                lo = bisect.bisect_left(positions, rstart, flush_k)
                if lo >= n_pos or positions[lo] >= rend:
                    continue
                if not aln.has_tag("NH") or aln.get_tag("NH") != 1:
                    continue
                hi = bisect.bisect_left(positions, rend, lo)
                seq = aln.query_sequence
                if seq is None:
                    continue
                quals = aln.query_qualities
                qname = aln.query_name
                cigartuples = aln.cigartuples
                if not cigartuples:
                    continue
                ref_pos = rstart
                q_pos = 0
                k = lo
                target = positions[k]
                for op, length in cigartuples:
                    if op in (0, 7, 8):  # M, =, X
                        ref_end_op = ref_pos + length
                        while k < hi and target < ref_end_op:
                            qp = q_pos + (target - ref_pos)
                            base = seq[qp]
                            qual = 255 if quals is None else int(quals[qp])
                            site_reads = active.setdefault(k, {})
                            prev = site_reads.get(qname)
                            if prev is None:
                                site_reads[qname] = (base, qual)
                            else:
                                prev_base, prev_qual = prev
                                if base == prev_base:
                                    site_reads[qname] = (base, min(prev_qual + qual, 200))
                                elif prev_qual > qual:
                                    site_reads[qname] = (prev_base, int(0.8 * prev_qual))
                                else:
                                    site_reads[qname] = (base, int(0.8 * qual))
                            k += 1
                            if k < hi:
                                target = positions[k]
                        ref_pos = ref_end_op
                        q_pos += length
                    elif op in (2, 3):  # D, N
                        ref_pos += length
                        while k < hi and target < ref_pos:
                            k += 1
                            if k < hi:
                                target = positions[k]
                    elif op in (1, 4):  # I, S
                        q_pos += length
                    if k >= hi:
                        break

            while flush_k < n_pos:
                flush_site(flush_k)
                flush_k += 1

    return counts1, counts2, counts_other


def main() -> None:
    args = args_parser()
    start = time.time()
    var_df = pd.read_table(args.variant, sep="\t", header=0)
    var_cols = var_df.columns.tolist()
    c1, c2, other = count_all_sites(args.bam, var_df)
    out = var_df.copy()
    out["count1"] = c1
    out["count2"] = c2
    out["other"] = other
    out = out.sort_values(by=var_cols[:2])
    out.to_csv(args.output + ".txt", sep="\t", index=False)
    elapsed = time.time() - start
    print(f"Wrote {args.output}.txt ({len(out)} sites) in {elapsed:.1f}s")


if __name__ == "__main__":
    main()
