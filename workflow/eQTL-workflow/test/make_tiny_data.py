#!/usr/bin/env python
"""Create a miniature FASTA/GTF/FASTQ set for Snakemake dry-run and DAG tests.

Does not attempt to be biologically realistic enough for GATK/STAR to call
real eQTLs; it only provides valid gzip FASTQ + reference files so the
workflow can be instantiated without touching the 5 T production dataset.
"""
from __future__ import annotations

import argparse
import gzip
import textwrap
from pathlib import Path

CHROMS = {
    "pseudochromosome_1": 800,
    "pseudochromosome_2": 600,
}


def write_fasta(path: Path) -> dict[str, str]:
    seqs = {}
    alphabet = "ACGT"
    with path.open("w") as handle:
        for chrom, length in CHROMS.items():
            seq = "".join(alphabet[i % 4] for i in range(length))
            seqs[chrom] = seq
            handle.write(f">{chrom}\n")
            handle.write("\n".join(textwrap.wrap(seq, 60)) + "\n")
    return seqs


def write_gtf(path: Path) -> None:
    genes = [
        ("pseudochromosome_1", 50, 180, "gene:tetur01g00010"),
        ("pseudochromosome_1", 400, 520, "gene:tetur01g00020"),
        ("pseudochromosome_2", 80, 200, "gene:tetur02g00010"),
        ("pseudochromosome_2", 350, 480, "gene:tetur02g00020"),
    ]
    with path.open("w") as handle:
        for chrom, start, end, gid in genes:
            handle.write(
                f'{chrom}\tmini\tgene\t{start}\t{end}\t.\t+\t.\tgene_id "{gid}";\n'
            )
            handle.write(
                f'{chrom}\tmini\texon\t{start}\t{end}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{gid}.1";\n'
            )


def write_fastq(path: Path, seq: str, n_reads: int, read_len: int, seed: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        for i in range(n_reads):
            start = (seed * 7 + i * 11) % max(1, len(seq) - read_len)
            fragment = seq[start : start + read_len]
            if len(fragment) < read_len:
                fragment = (fragment + "A" * read_len)[:read_len]
            qual = "I" * read_len
            handle.write(f"@r{seed}_{i}/1\n{fragment}\n+\n{qual}\n")


def write_samples_tsv(path: Path, fq_dir: Path) -> None:
    rows = ["sample\trole\tfq1\tfq2"]
    mapping = [
        ("R", "parent_R"),
        ("S", "parent_S"),
        ("F3_1", "f3"),
        ("F3_2", "f3"),
        ("F3_3", "f3"),
    ]
    for sample, role in mapping:
        r1 = fq_dir / f"{sample}_1.fastq.gz"
        r2 = fq_dir / f"{sample}_2.fastq.gz"
        rows.append(f"{sample}\t{role}\t{r1}\t{r2}")
    path.write_text("\n".join(rows) + "\n")


def write_config(path: Path, fasta: Path, gtf: Path, samples: Path, results: Path) -> None:
    path.write_text(
        f"""samples: {samples}
fasta: {fasta}
gtf: {gtf}
results_dir: {results}

star:
  threads: 1
  twopass: true
  align_intron_max: 1000
  sjdb_overhang: 49
  genome_sa_index_nbases: auto

bwa:
  threads: 1

gatk:
  markdup_java_xmx: 2g
  haplotypecaller_java_xmx: 2g
  joint_java_xmx: 2g

htseq:
  stranded: reverse
  feature_type: exon
  idattr: gene_id
  extra: "--nonunique none"

vcf_filter:
  mapping_quality: 40.0
  qualdepth: 2.0
  strandodds: 3.0

genotype:
  zero_allele: count1
  dilute: true
  dilute_step: 50
  extension_snp: 3
  extension_range: 200

eqtl:
  pvalue: 0.01
  fdr: 0.01
  max_rf: 0.4
  min_lod: 3
  cis_distance: 800000
"""
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("-o", "--outdir", required=True)
    args = parser.parse_args()
    root = Path(args.outdir).resolve()
    ref = root / "data" / "ref"
    fq = root / "data" / "fastq"
    ref.mkdir(parents=True, exist_ok=True)
    fq.mkdir(parents=True, exist_ok=True)
    fasta = ref / "tiny.fa"
    gtf = ref / "tiny.gtf"
    seqs = write_fasta(fasta)
    write_gtf(gtf)
    combined = seqs["pseudochromosome_1"] + seqs["pseudochromosome_2"]
    for i, sample in enumerate(["R", "S", "F3_1", "F3_2", "F3_3"]):
        write_fastq(fq / f"{sample}_1.fastq.gz", combined, n_reads=40, read_len=50, seed=i + 1)
        rc = combined[::-1].translate(str.maketrans("ACGT", "TGCA"))
        write_fastq(fq / f"{sample}_2.fastq.gz", rc, n_reads=40, read_len=50, seed=i + 17)
    samples = root / "samples.tsv"
    write_samples_tsv(samples, fq)
    write_config(root / "config.yaml", fasta, gtf, samples, root / "results")
    print(f"tiny dataset written under {root}")


if __name__ == "__main__":
    main()
