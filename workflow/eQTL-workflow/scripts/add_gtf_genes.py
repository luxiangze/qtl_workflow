import argparse
import re
from pathlib import Path


def add_genes(gff, gtf, fai):
    lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in Path(fai).read_text().splitlines()}

    def normalize(fields):
        chrom = fields[0]
        if chrom not in lengths and re.fullmatch(r"scaffold_0*\d+", chrom):
            chrom = "scaffold_" + str(int(chrom.split("_")[1]))
        if chrom not in lengths or int(fields[4]) > lengths[chrom]:
            raise ValueError(f"annotation contig/coordinate incompatible with FASTA: {fields[0]}:{fields[4]}")
        fields[0] = chrom
        return fields

    rows = []
    for line in Path(gtf).read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            rows.append("\t".join(normalize(line.split("\t"))))
    content = "\n".join(rows) + "\n"
    ids = set(re.findall(r'gene_id "([^"]+)"', content))
    genes = []
    covered = set()
    for line in Path(gff).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split("\t")
        if fields[2] != "gene":
            continue
        attrs = dict(token.split("=", 1) for token in fields[8].split(";") if "=" in token)
        gene = attrs["ID"]
        if gene in ids:
            covered.add(gene)
            fields[8] = f'gene_id "{gene}";'
            genes.append("\t".join(normalize(fields)))
    if covered != ids:
        raise ValueError(f"GTF gene IDs missing from GFF3: {sorted(ids - covered)[:10]}")
    Path(gtf).write_text("\n".join(genes) + "\n" + content)
    print(f"GTF: {len(ids)} gene IDs, {len(genes)} gene features; contigs validated against FASTA")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gff", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--fai", required=True)
    args = parser.parse_args()
    add_genes(args.gff, args.gtf, args.fai)


if __name__ == "__main__":
    main()
