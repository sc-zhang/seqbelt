"""VCF variant file utilities."""
from bisect import bisect_right

from ..io import open_text


def _merge_bed_intervals(intervals):
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged


def extract_vcf(in_vcf, in_bed, out_vcf):
    bed_db = {}
    with open_text(in_bed, "r") as f_in:
        for line in f_in:
            if not line.strip():
                continue
            data = line.strip().split()
            bed_db.setdefault(data[0], []).append([int(data[1]), int(data[2])])
    # Pre-sort and merge intervals for consistent binary search results.
    index_db = {}
    for chrn, intervals in bed_db.items():
        merged = _merge_bed_intervals(intervals)
        index_db[chrn] = ([m[0] for m in merged], [m[1] for m in merged])

    def in_bed(chrn, pos):
        if chrn not in index_db:
            return False
        starts, ends = index_db[chrn]
        idx = bisect_right(starts, pos) - 1
        return idx >= 0 and ends[idx] >= pos

    with open_text(in_vcf, "r") as f_in, open_text(out_vcf, "w") as f_out:
        for line in f_in:
            if not line.strip():
                continue
            if line[:1] == "#":
                f_out.write(line)
                continue
            data = line.strip().split()
            if in_bed(data[0], int(data[1])):
                f_out.write(line)


def subset_vcf(in_vcf, in_list, out_vcf, missing_rate=0.4):
    sp_list = []
    with open_text(in_list, "r") as f_in:
        for line in f_in:
            if line.strip():
                sp_list.append(line.strip())

    with open_text(in_vcf, "r") as f_in, open_text(out_vcf, "w") as f_out:
        col_db = []
        for line in f_in:
            data = line.strip().split()
            if not data:
                continue
            pub_info = data[0:9]
            if data[0][0] == "#":
                for i in range(9, len(data)):
                    if data[i] in sp_list:
                        col_db.append(i)
            cnt_mis = 0
            out_str = ""
            for i in col_db:
                out_str += "\t" + data[i]
                if data[i] in ("./.", ".|."):
                    cnt_mis += 1
            if len(col_db) > 0 and cnt_mis * 1.0 / len(col_db) > missing_rate:
                continue
            f_out.write("\t".join(pub_info))
            f_out.write(out_str + "\n")


def register(subparsers):
    group = subparsers.add_parser("vcf", help="VCF variant file tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="vcf subcommands")
    cmds.required = True

    p = cmds.add_parser("extract", help="Extract VCF sites overlapping BED intervals")
    p.add_argument("-i", "--input", required=True, help="Input VCF file (supports .gz)")
    p.add_argument("-b", "--bed", required=True, help="BED interval file")
    p.add_argument("-o", "--output", required=True, help="Output VCF file")
    p.set_defaults(func=lambda a: extract_vcf(a.input, a.bed, a.output))

    p = cmds.add_parser("subset", help="Extract a sample subset from a VCF and filter sites by missing rate")
    p.add_argument("-i", "--input", required=True, help="Input VCF file (supports .gz)")
    p.add_argument("-l", "--list", required=True, help="List of sample names")
    p.add_argument("-o", "--output", required=True, help="Output VCF file (supports .gz)")
    p.add_argument("-m", "--missing-rate", type=float, default=0.4, help="Missing rate threshold, default 0.4")
    p.set_defaults(func=lambda a: subset_vcf(a.input, a.list, a.output, a.missing_rate))
