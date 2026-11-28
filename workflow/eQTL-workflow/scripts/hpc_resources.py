import re


def assign_nodes(samples, nodes):
    ordered = sorted(samples, key=lambda s: int(re.search(r"\d+$", s).group()))
    weights = {name: spec.get("weight", spec["cpus"]) for name, spec in nodes.items()}
    credit = dict.fromkeys(nodes, 0)
    result = {}
    for sample in ordered:
        for name, weight in weights.items():
            credit[name] += weight
        chosen = max(credit, key=credit.get)
        credit[chosen] -= sum(weights.values())
        result[sample] = chosen
    return result


MEMORY = {
    # the RustFS client buffers a sizeable chunk of the object in memory,
    # so the download job needs more than the 1 GB of a pure streaming copy
    "fetch_fastq": 4096, "fastp_parent": 8000, "bwa_mem": 40000,
    "reference_fasta": 1000, "reference_gtf": 4000,
    "faidx": 1000, "dict": 4000, "chrlen": 1000, "bwa_index": 4000,
    "star_index": 16000, "star_align": 12000, "mark_duplicates": 24000,
    "scatter_intervals": 1000, "haplotypecaller": 20000, "gather_gvcf": 20000,
    "joint_genotype": 24000, "prepare_external_parental_vcf": 4000, "filter_parental_snps": 16000,
    "htseq_count": 9000, "merge_counts": 4000, "deseq_norm": 16000,
    "quantile_norm": 16000, "allele_count": 5000, "allele2genotype": 1000,
    "genotype_block": 1000, "merge_blocks": 8000, "block2bin": 2000,
    "bin_genotype": 4000, "rename_bins": 2000, "matrixeqtl": 8000,
    "marker_association": 8000, "parse_eqtl": 4000,
    "classify_cis_trans": 2000, "block_recombination_stats": 4000,
    "infer_strandedness": 1000, "publish_results": 1000,
    "prepare_figure_tables": 4000, "render_figures": 4000, "publish_figures": 1000,
    "prepare_figure1_tables": 4000, "render_figure1": 4000, "publish_figure1": 1000,
}

# The eQTL stage reservations above are the measured peak RSS of the rules
# (trial run on the real block data: 458 individuals, 2,056 bins, 19,087
# genes), rounded up with a margin:
#
#   rule                peak RSS   runtime   previous reservation
#   block2bin              242 MB     22 s   16000 MB
#   bin_genotype            95 MB    18 min   16000 MB
#   rename_bins            129 MB      1 s    8000 MB
#   matrixeqtl           2187 MB     54 s   32000 MB
#   marker_association    2058 MB     87 s   64000 MB
#   parse_eqtl            1069 MB     32 s   16000 MB
#   classify_cis_trans     109 MB      1 s    4000 MB
#
# The old numbers reserved far more than the jobs use.  The cluster is memory
# bound (other workflows of the account hold ~150 GB of the 360 GB of RAM
# with jobs that run until the end of the month), so every gigabyte that is
# reserved but not used keeps a real job from starting.
#
# The preprocessing reservations are calibrated from the completed production
# runs (peak RSS of the cgroup, sacct MaxRSS, n = 461 htseq / 464
# allele_count jobs):
#
#   rule                p50      p95      max    reservation
#   htseq_count        2.67 GB  4.91 GB 14.90 GB   9000 MB
#   allele_count       0.74 GB  1.45 GB  3.38 GB   5000 MB
#   allele2genotype    0.22 GB  0.23 GB  0.23 GB   1000 MB
#   genotype_block     0.20 GB  0.21 GB  0.22 GB   1000 MB
#
# Note: SNP_allele_count.py now uses a per-chromosome coordinate sweep-line
# that flushes completed SNP sites as reference_start advances, keeping peak
# anonymous heap well below the 5,000 MB reservation even for large SNP panels
# and deep libraries.
#
# The cgroup limit (ConstrainRAMSpace=yes) is enforced on the *anon* part of
# the memory only: the peak RSS above is dominated by reclaimable page cache
# of the mmapped BAM, which is why a job with a 4000 MB reservation ran to
# 14.9 GB RSS without being killed.  The one sample that was ever OOM
# killed (G295_59, three attempts, each killed at exactly its limit) needs
# 5.39 GiB of anon memory, so 9000 MB keeps a 1.6x margin over the worst
# observed case while fitting 9 jobs instead of 7 on node4.  Do not lower
# htseq_count below 6000 MB: G295_59 dies at 4000 MB.
