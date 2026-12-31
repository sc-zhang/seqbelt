"""AGP assembly file utilities."""
from ..io import open_text
from ..message import emit


def stat_agp(in_agp):
    asm_db = {}
    total_tig = 0
    unchor_tig = 0
    unchor_tig_size = 0
    asm_size = 0
    with open_text(in_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] == "U":
                continue
            chrn = data[0]
            total_tig += 1
            ep = int(data[2])
            if data[0] != data[5] and chrn[:3] not in ("tig", "utg", "ctg"):
                allele = chrn[-1]
                chrn = chrn[:-1]
                asm_db.setdefault(chrn, {})[allele] = ep
            else:
                unchor_tig += 1
                unchor_tig_size += ep

    alleles = set()
    for chrn in asm_db:
        alleles.update(asm_db[chrn])
        for allele in asm_db[chrn]:
            asm_size += asm_db[chrn][allele]

    if alleles:
        emit("\t%s" % "\t".join(sorted(alleles)))
    for chrn in sorted(asm_db):
        emit(chrn, end="")
        for allele in sorted(asm_db[chrn]):
            emit("\t%s" % "{:,}".format(asm_db[chrn][allele]), end="")
        emit("")
    emit("No. of unanchored contigs\t%s" % "{:,}".format(unchor_tig))
    emit("Unanchored sequences (Mb)\t%s" % "{:,}".format(unchor_tig_size * 1.0 / 1e6))
    emit("Total no. of contigs\t%s" % "{:,}".format(total_tig))
    emit("Total assembled size (Mb)\t%s" % "{:,}".format(asm_size * 1.0 / 1e6))


def stat_agp_detail(in_agp, out_csv):
    asm_db = {}
    unanc_cnt = 0
    unanc_len = 0
    anc_cnt = 0
    anc_len = 0
    gap_cnt = 0
    gap_len = 0
    with open_text(in_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] == "U":
                gap_cnt += 1
                gap_len += 100
            else:
                chrn = data[0]
                if chrn[:3] not in ("tig", "utg", "ctg") and data[0] != data[5]:
                    allele = chrn[-1]
                    chrn = chrn[:-1]
                    entry = asm_db.setdefault(chrn, {}).setdefault(
                        allele, {"cnt": 0, "len": 0}
                    )
                    entry["cnt"] += 1
                    entry["len"] = int(data[2])
                    anc_cnt += 1
                    anc_len += int(data[7])
                else:
                    unanc_cnt += 1
                    unanc_len += int(data[2])

    with open_text(out_csv, "w") as fout:
        first_chr = sorted(asm_db)[0] if asm_db else None
        if first_chr is None:
            fout.write(",\n")
        else:
            fout.write(",%s\n" % (",,".join(sorted(asm_db[first_chr]))))
        for chrn in sorted(asm_db):
            info = [chrn]
            for allele in sorted(asm_db[chrn]):
                info.append("\"%s\"" % "{:,}".format(asm_db[chrn][allele]["cnt"]))
                info.append("\"%s\"" % "{:,}".format(asm_db[chrn][allele]["len"]))
            fout.write("%s\n" % ",".join(info))
        fout.write("Anchored contigs,\"%s\",\"%s\"\n" % ("{:,}".format(anc_cnt), "{:,}".format(anc_len / 1e6)))
        fout.write("Unanchored contigs,\"%s\",\"%s\"\n" % ("{:,}".format(unanc_cnt), "{:,}".format(unanc_len / 1e6)))
        fout.write("Gaps,\"%s\",\"%s\"\n" % ("{:,}".format(gap_cnt), "{:,}".format(gap_len / 1e6)))
        fout.write(
            "Total,\"%s\",\"%s\"\n"
            % ("{:,}".format(anc_cnt + unanc_cnt), "{:,}".format((anc_len + unanc_len) / 1e6))
        )


def _get_tig_pos_of_chr(in_file):
    pos_db = {}
    with open_text(in_file, "r") as f_in:
        for line in f_in:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] == "U":
                continue
            chrn = data[0]
            spos = int(data[1])
            epos = int(data[2])
            tig = data[5]
            direct = data[-1]
            pos_db[tig] = [chrn, spos, epos, direct]
    return pos_db


def convert_qtl_info(in_qtl, in_agp, out_qtl):
    tig_on_chr = _get_tig_pos_of_chr(in_agp)
    with open_text(in_qtl, "r") as fin, open_text(out_qtl, "w") as fout:
        for line in fin:
            data = line.strip().split()
            if not data:
                continue
            if data[0] == "Pop":
                data.extend(["ActChr", "Left_Pos", "Right_Pos", "Direct"])
            else:
                ltig, lpos = data[4].split("_")
                rtig, rpos = data[5].split("_")
                lpos = int(lpos)
                rpos = int(rpos)
                lchr, lsp, lep, ld = tig_on_chr[ltig]
                rchr, rsp, rep, rd = tig_on_chr[rtig]
                if lchr != rchr:
                    emit(data[1] + "\t" + lchr + "\t" + rchr)
                    continue
                if ld == "-":
                    lpos = lep - lpos + 1
                else:
                    lpos = lsp + lpos - 1
                if rd == "-":
                    rpos = rep - rpos + 1
                else:
                    rpos = rsp + rpos - 1
                if lpos > rpos:
                    lpos, rpos = rpos, lpos
                    direct = "-"
                else:
                    direct = "+"
                data.extend([lchr, str(lpos), str(rpos), direct])
            fout.write("%s\n" % "\t".join(data))


def register(subparsers):
    group = subparsers.add_parser("agp", help="AGP assembly file tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="agp subcommands")
    cmds.required = True

    p = cmds.add_parser("stat", help="Summarize haplotype chromosome lengths and unanchored contigs from an AGP file")
    p.add_argument("-i", "--input", required=True, help="Input AGP file")
    p.set_defaults(func=lambda a: stat_agp(a.input))

    p = cmds.add_parser("stat-detail", help="Summarize anchored/unanchored contigs and gaps, and write a CSV report")
    p.add_argument("-i", "--input", required=True, help="Input AGP file")
    p.add_argument("-o", "--output", required=True, help="Output CSV file")
    p.set_defaults(func=lambda a: stat_agp_detail(a.input, a.output))

    p = cmds.add_parser("convert-qtl", help="Convert contig-level QTL positions to chromosome-level coordinates")
    p.add_argument("-i", "--input", required=True, help="Input QTL file")
    p.add_argument("-a", "--agp", required=True, help="Input AGP file")
    p.add_argument("-o", "--output", required=True, help="Output QTL file")
    p.set_defaults(func=lambda a: convert_qtl_info(a.input, a.agp, a.output))
