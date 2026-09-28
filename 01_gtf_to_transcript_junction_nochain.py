import argparse
from collections import defaultdict


def parse_gtf_attributes(attr_string):
    attrs = {}
    for item in attr_string.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if " " not in item:
            continue
        key, value = item.split(" ", 1)
        attrs[key] = value.replace('"', '').strip()
    return attrs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    tx_exons = defaultdict(list)
    tx_gene_id = {}
    tx_gene_name = {}
    tx_chrom = {}
    tx_strand = {}

    with open(args.gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue

            chrom, source, feature, start, end, score, strand, frame, attr = fields

            if feature != "exon":
                continue

            attrs = parse_gtf_attributes(attr)

            transcript_id = attrs.get("transcript_id")
            gene_id = attrs.get("gene_id", "NA")
            gene_name = attrs.get("gene_name", gene_id)

            if transcript_id is None:
                continue

            start = int(start)
            end = int(end)

            tx_exons[transcript_id].append((start, end))
            tx_gene_id[transcript_id] = gene_id
            tx_gene_name[transcript_id] = gene_name
            tx_chrom[transcript_id] = chrom
            tx_strand[transcript_id] = strand

    with open(args.out, "w") as out:
        out.write(
            "transcript_id\tgene_id\tgene_name\tchrom\tstrand\t"
            "n_exons\tn_junctions\tjunction_chain\n"
        )

        for tx, exons in tx_exons.items():
            chrom = tx_chrom[tx]
            strand = tx_strand[tx]
            gene_id = tx_gene_id.get(tx, "NA")
            gene_name = tx_gene_name.get(tx, gene_id)

            exons = sorted(exons, key=lambda x: x[0])

            junctions = []

            for i in range(len(exons) - 1):
                intron_start = exons[i][1] + 1
                intron_end = exons[i + 1][0] - 1

                if intron_start <= intron_end:
                    # 注意：junction_id 不再带 strand
                    # strand 仍然保留在单独的 strand 列里
                    junction_id = f"{chrom}:{intron_start}-{intron_end}"
                    junctions.append(junction_id)

            out.write(
                f"{tx}\t{gene_id}\t{gene_name}\t{chrom}\t{strand}\t"
                f"{len(exons)}\t{len(junctions)}\t"
                f"{';'.join(junctions) if junctions else 'NA'}\n"
            )


if __name__ == "__main__":
    main()