import argparse
import gzip


def smart_open(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def find_col(header, candidates):
    lower = [x.lower() for x in header]
    for c in candidates:
        if c.lower() in lower:
            return lower.index(c.lower())
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--default_sample", default="ALL")
    parser.add_argument("--read_col", default=None)
    parser.add_argument("--tx_col", default=None)
    parser.add_argument("--sample_col", default=None)
    args = parser.parse_args()

    with smart_open(args.input) as f:
        header = f.readline().rstrip("\n").split("\t")

        if args.read_col:
            read_col = header.index(args.read_col)
        else:
            read_col = find_col(
                header,
                ["read_id", "read_name", "read", "readid", "read_name_or_id"]
            )

        if args.tx_col:
            tx_col = header.index(args.tx_col)
        else:
            tx_col = find_col(
                header,
                ["transcript_id", "isoform_id", "transcript", "isoform"]
            )

        if args.sample_col:
            sample_col = header.index(args.sample_col)
        else:
            sample_col = find_col(
                header,
                ["sample", "sample_id", "file_name", "filename", "library", "condition"]
            )

        if read_col is None or tx_col is None:
            raise RuntimeError(
                "无法自动识别 read_id 或 transcript_id 列。\n"
                f"当前表头是：{header}\n"
                "需要手动指定：--read_col 列名 --tx_col 列名"
            )

        with open(args.out, "w") as out:
            out.write("sample\tread_id\ttranscript_id\n")

            for line in f:
                fields = line.rstrip("\n").split("\t")
                if len(fields) <= max(read_col, tx_col):
                    continue

                read_id = fields[read_col]
                tx = fields[tx_col]

                if read_id in ("", "NA", "."):
                    continue
                if tx in ("", "NA", ".", "None"):
                    continue

                if sample_col is not None and len(fields) > sample_col:
                    sample = fields[sample_col]
                else:
                    sample = args.default_sample

                out.write(f"{sample}\t{read_id}\t{tx}\n")


if __name__ == "__main__":
    main()
