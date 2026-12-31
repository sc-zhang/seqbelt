"""GFF3 annotation file utilities."""
import re
import time

from ..io import open_text
from ..message import emit
from ..parallel import add_jobs_argument, run_parallel


def extract_gene_from_gff(in_list, in_gff, out_bed):
    with open_text(in_list, "r") as f_in:
        id_set = set(line.strip() for line in f_in)
    with open_text(in_gff, "r") as f_in, open_text(out_bed, "w") as f_out:
        for line in f_in:
            if line[:1] == "#" or not line.strip():
                continue
            data = line.strip().split()
            if data[2] != "gene":
                continue
            gid = data[8].split(";")[0].split("=")[1]
            if gid in id_set:
                f_out.write("%s\t%s\t%s\t%s\n" % (data[0], data[3], data[4], gid))


def get_genes_region_from_gff(gene_list, in_gff, out_bed):
    with open_text(gene_list, "r") as f_in:
        genes = set(line.strip() for line in f_in)
    with open_text(in_gff, "r") as f_in, open_text(out_bed, "w") as f_out:
        for line in f_in:
            if line[:1] == "#" or not line.strip():
                continue
            data = line.strip().split()
            if data[2] != "gene":
                continue
            gid = data[8].split(";")[1].split("=")[1]
            if gid in genes:
                f_out.write("%s\t%s\t%s\t%s\n" % (data[0], data[3], data[4], gid))


def get_gff_with_list(in_gff, in_list, out_gff):
    use_id = {}
    with open_text(in_list, "r") as fin:
        for line in fin:
            use_id[line.strip()] = 1

    with open_text(in_gff, "r") as fin, open_text(out_gff, "w") as fout:
        fout.write("#gff-version 3\n")
        is_write = False
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[2] == "gene":
                if "Name" in data[8]:
                    regexp = r"Name=(.*)"
                else:
                    regexp = r"ID=(.*)"
                gid = re.findall(regexp, data[8])[0].split(";")[0]
                is_write = gid in use_id
            if is_write:
                fout.write(line)


_GENE_RANGE_DB = None
_GENE_RANGE_TD = 0.0


def _init_gene_range_worker(gff_db, td):
    global _GENE_RANGE_DB, _GENE_RANGE_TD
    _GENE_RANGE_DB = gff_db
    _GENE_RANGE_TD = td


def _genes_in_range_line(line):
    data = line.strip().split("\t")
    if len(data) < 3 or line[:1] == "#":
        return ""
    chrn = data[0]
    if chrn not in _GENE_RANGE_DB:
        return ""
    x = int(data[1])
    y = int(data[2])
    names = []
    for gene in _GENE_RANGE_DB[chrn]:
        gdata = gene.split("\t")
        gs = int(gdata[0])
        ge = int(gdata[1])
        if (gs <= x <= ge) or (gs <= y <= ge) or (x <= gs and y >= ge):
            start_pos = x if x >= gs else gs
            end_pos = y if y <= ge else ge
            if (end_pos - start_pos + 1) * 1.0 / (y - x + 1) >= _GENE_RANGE_TD:
                names.append(gdata[2])
    if not names:
        return ""
    return line.strip() + "".join("\t" + name for name in names) + "\n"


def get_genes_from_range(gff_file, bed_file, out_file, threshold, jobs=1):
    """threshold is a percentage (e.g. 50 means 50%)."""
    td = threshold / 100.0
    gff_db = {}
    with open_text(gff_file, "r") as gff:
        for line in gff:
            data = line.strip().split("\t")
            if len(data) > 3 and data[2] == "gene":
                gff_db.setdefault(data[0], []).append(
                    "%s\t%s\t%s" % (data[3], data[4], data[8].split(";")[0][3:])
                )
    for key in gff_db:
        gff_db[key].sort(key=lambda s: int(s.split("\t")[0]))

    with open_text(bed_file, "r") as bed:
        bed_lines = list(bed)
    results = run_parallel(
        _genes_in_range_line,
        bed_lines,
        jobs,
        initializer=_init_gene_range_worker,
        initargs=(gff_db, td),
        chunksize=100,
    )
    with open_text(out_file, "w") as out:
        out.write("".join(results))


def find_gff_ovlp_regions(in_gff3, out_bed):
    gff3_db = {}
    with open_text(in_gff3, "r") as fin:
        for line in fin:
            if line[:1] == "#" or not line.strip():
                continue
            data = line.strip().split()
            if data[2] != "gene":
                continue
            chrn = data[0]
            sp = int(data[3])
            ep = int(data[4])
            direct = data[6]
            gn = data[8].split(";")[1].split("=")[1]
            gff3_db.setdefault(chrn, {}).setdefault(direct, []).append([sp, ep, gn])

    def write_group(fout, chrn, direct, group):
        if len(group) > 1:
            for sp, ep, gn in group:
                fout.write("%s\t%d\t%d\t%s\t%s\n" % (chrn, sp, ep, direct, gn))
            fout.write("###\n")

    with open_text(out_bed, "w") as fout:
        for chrn in sorted(gff3_db):
            for direct in sorted(gff3_db[chrn]):
                tmp_list = []
                pos_list = sorted(gff3_db[chrn][direct])
                last_e = 0
                for sp, ep, gn in pos_list:
                    if not tmp_list:
                        tmp_list.append([sp, ep, gn])
                    elif sp <= last_e:
                        tmp_list.append([sp, ep, gn])
                    else:
                        write_group(fout, chrn, direct, tmp_list)
                        tmp_list = [[sp, ep, gn]]
                    last_e = ep
                # Include the final overlapping gene group (fixed from the original script).
                write_group(fout, chrn, direct, tmp_list)


def sort_gff3(chr_pre, in_gff, out_gff):
    id_db = {}
    gff_db = {}
    with open_text(in_gff, "r") as f_in:
        current_id = None
        for line in f_in:
            data = line.strip().split()
            if line[:1] == "#" or not line.strip() or len(data) < 9:
                continue
            if data[2] == "gene":
                chrn = data[0]
                s_p = int(data[3])
                current_id = data[8].split(";")[0].split("=")[1]
                id_db.setdefault(chrn, []).append([s_p, current_id])
                gff_db[current_id] = []
            if current_id is not None:
                gff_db[current_id].append(line)

    new_id_db = {}
    ordered_id = []
    tig_base = 10
    for chrn in sorted(
        id_db,
        key=lambda x: int(re.findall(r"\d+", x)[0]) if re.findall(r"\d+", x) else 1000,
    ):
        base = 10
        for info in sorted(id_db[chrn]):
            if chrn[:3].lower() == "chr":
                matches = re.findall(r"(\d+)([A-Z]*)", chrn)
                if matches:
                    idx = int(matches[0][0])
                    hap = matches[0][1]
                else:
                    idx = 0
                    hap = ""
                if not hap:
                    hap = "G"
                new_id = "%s.%02d%s%07d" % (chr_pre, idx, hap, base)
                base += 10
            else:
                new_id = "%s.%08d" % (chr_pre, tig_base)
                tig_base += 10
            ordered_id.append(info[1])
            new_id_db[info[1]] = new_id

    with open_text(out_gff, "w") as fout:
        fout.write("###gff version 3\n")
        for ori_id in ordered_id:
            mrna_idx = 1
            gid = new_id_db[ori_id]
            mrid = gid
            other_idx_db = {}
            for line in gff_db[ori_id]:
                data = line.strip().split()
                if data[2] == "gene":
                    data[8] = "ID=%s;Name=%s" % (gid, gid)
                elif data[2] == "mRNA":
                    mrid = "%s.t%d" % (gid, mrna_idx)
                    mrna_idx += 1
                    other_idx_db = {}
                    data[8] = "ID=%s;Name=%s;Parent=%s" % (mrid, mrid, gid)
                else:
                    feature = data[2]
                    if feature not in other_idx_db:
                        other_idx_db[feature] = 1
                    other_id = "%s.%s%d" % (mrid, feature, other_idx_db[feature])
                    other_idx_db[feature] += 1
                    data[8] = "ID=%s;Name=%s;Parent=%s" % (other_id, other_id, mrid)
                fout.write("%s\n" % "\t".join(data))
            fout.write("###\n")


def rename_id(chr_pre, in_gff, out_gff, in_fastas, out_fastas, rename_list="rename_list.txt"):
    id_db = {}
    gff_db = {}
    with open_text(in_gff, "r") as f_in:
        current_id = None
        for line in f_in:
            data = line.strip().split()
            if line[:1] == "#" or not line.strip() or len(data) < 9:
                continue
            if data[2] == "gene":
                chrn = data[0]
                s_p = int(data[3])
                current_id = data[8].split(";")[0].split("=")[1]
                id_db.setdefault(chrn, []).append([s_p, current_id])
                gff_db[current_id] = []
            if current_id is not None:
                gff_db[current_id].append(line)

    new_id_db = {}
    ordered_id = []
    with open_text(rename_list, "w") as f_out:
        tig_base = 10
        for chrn in sorted(id_db):
            base = 10
            for info in sorted(id_db[chrn]):
                if chrn[:3].lower() == "chr":
                    matches = re.findall(r"(\d+)([A-Za-z]*)", chrn)
                    if matches:
                        idx = int(matches[0][0])
                        hap = matches[0][1].upper() or "G"
                    else:
                        idx = 0
                        hap = "G"
                    new_id = "%s.%02d%s%07d" % (chr_pre, idx, hap, base)
                    base += 10
                else:
                    new_id = "%s.%08d" % (chr_pre, tig_base)
                    tig_base += 10
                f_out.write("%s\t%d\t%s\t%s\n" % (chrn, info[0], info[1], new_id))
                ordered_id.append(info[1])
                new_id_db[info[1]] = new_id

    with open_text(out_gff, "w") as fout:
        fout.write("###gff version 3\n")
        for ori_id in ordered_id:
            for line in gff_db[ori_id]:
                fout.write(line.replace(ori_id, new_id_db[ori_id]))
            fout.write("\n")

    in_fasta_list = in_fastas.split(",")
    out_fasta_list = out_fastas.split(",")
    if len(in_fasta_list) != len(out_fasta_list):
        raise ValueError("The number of input and output FASTA files must match")
    for in_fa, out_fa in zip(in_fasta_list, out_fasta_list):
        with open_text(in_fa, "r") as f_in, open_text(out_fa, "w") as f_out:
            suf = in_fa.split(".")[-1].lower()
            for line in f_in:
                if line[:1] == ">":
                    raw = line.strip()[1:]
                    parts = raw.split()
                    first = parts[0] if parts else raw
                    # Match both full FASTA headers and first-token headers
                    old_id = raw if raw in new_id_db else (first if first in new_id_db else None)
                    if old_id is not None:
                        line = line.replace(old_id, new_id_db[old_id], 1)
                    f_out.write(line)
                elif suf in ("fasta", "fa"):
                    f_out.write(line)
                else:
                    data = line.strip().split()
                    if data and data[0] in new_id_db:
                        f_out.write(line.replace(data[0], new_id_db[data[0]], 1))
                    else:
                        f_out.write(line)


def get_gene_ctg(chr_list, sp, ep):
    infos = []
    for info in chr_list:
        chsp = info[0]
        chep = info[1]
        ovlp = min(chep, ep) - max(chsp, sp)
        if ovlp >= 0:
            infos.append([ovlp, info])
    if infos:
        return sorted(infos, reverse=True)[0][1]
    return []


def transfer_gff3_with_agp(in_gff3, in_old_agp, in_new_agp, out_gff3):
    gff3_db = {}
    with open_text(in_gff3, "r") as fin:
        current_id = None
        for line in fin:
            if line[:1] == "#" or not line.strip():
                continue
            data = line.strip().split()
            if data[2] == "gene":
                current_id = data[8].split(";")[0].split("=")[-1]
                if current_id not in gff3_db:
                    gff3_db[current_id] = []
            if current_id is not None:
                gff3_db[current_id].append(line)

    old_agp_db = {}
    with open_text(in_old_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] == "U":
                continue
            chrn = data[0]
            sp = int(data[1])
            ep = int(data[2])
            direct = data[-1]
            tig = data[5]
            old_agp_db.setdefault(chrn, []).append([sp, ep, tig, direct])
    for chrn in old_agp_db:
        old_agp_db[chrn] = sorted(old_agp_db[chrn])

    new_agp_db = {}
    with open_text(in_new_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] == "U":
                continue
            tig = data[5]
            chrn = data[0]
            sp = int(data[1])
            ep = int(data[2])
            direct = data[-1]
            new_agp_db[tig] = [chrn, sp, ep, direct]

    with open_text(out_gff3, "w") as fout:
        fout.write("###gff version 3\n")
        for gid in sorted(gff3_db):
            data = None
            for line in gff3_db[gid]:
                tmp = line.strip().split()
                if tmp[2] == "gene":
                    data = tmp
                    break
            if data is None:
                continue
            chrn = data[0]
            sp = int(data[3])
            ep = int(data[4])
            match_ctg = get_gene_ctg(old_agp_db[chrn], sp, ep)
            if match_ctg == []:
                emit(gid, data)
            else:
                csp, cep, tig, tdir = match_ctg
                nchrn, nsp, nep, ndir = new_agp_db[tig]
                for line in gff3_db[gid]:
                    data = line.strip().split()
                    gsp = int(data[3])
                    gep = int(data[4])
                    gdir = data[6]
                    if tdir == "+":
                        gts = gsp - csp + 1
                        gte = gep - csp + 1
                    else:
                        gts = cep - gep + 1
                        gte = cep - gsp + 1
                    gtd = "+" if gdir == tdir else "-"
                    if ndir == "+":
                        gns = nsp + gts - 1
                        gne = nsp + gte - 1
                    else:
                        gns = nep - gte + 1
                        gne = nep - gts + 1
                    gnd = "+" if gtd == ndir else "-"
                    if gns <= 0 or gne <= 0:
                        continue
                    data[0] = nchrn
                    data[3] = str(gns)
                    data[4] = str(gne)
                    data[6] = gnd
                    fout.write("\t".join(data) + "\n")
            fout.write("\n")


def _merge_te_regions(regions):
    tmp_regions = []
    last_ep = 0
    for sp, ep in sorted(regions):
        if tmp_regions == []:
            tmp_regions.append(sp)
            last_ep = ep
        else:
            if sp > last_ep:
                tmp_regions.append(last_ep)
                tmp_regions.append(sp)
                last_ep = ep
            elif ep > last_ep:
                last_ep = ep
    tmp_regions.append(last_ep)
    new_regions = []
    for i in range(0, len(tmp_regions) - 1, 2):
        new_regions.append([tmp_regions[i], tmp_regions[i + 1]])
    return new_regions


def _calc_ovlp_ratio(regions, sp, ep):
    tmp_tes = []
    for rsp, rep in regions:
        ovlp = min(ep, rep) - max(sp, rsp) + 1
        if ovlp <= 0:
            continue
        tmp_tes.append([max(sp, rsp), min(ep, rep)])
    ovlp_len = 0
    if tmp_tes:
        for msp, mep in _merge_te_regions(tmp_tes):
            ovlp_len += mep - msp + 1
    return ovlp_len * 1.0 / (ep - sp + 1)


_TE_OVLP_DB = None


def _init_te_ovlp_worker(te_db):
    global _TE_OVLP_DB
    _TE_OVLP_DB = te_db


def _gene_te_ovlp_line(line):
    if not line.strip() or line[:1] == "#":
        return ""
    data = line.strip().split()
    if data[2] != "gene":
        return ""
    tig = data[0]
    if tig not in _TE_OVLP_DB:
        return ""
    gid = data[8].split(";")[0].split("=")[1]
    sp = int(data[3])
    ep = int(data[4])
    if sp > ep:
        sp, ep = ep, sp
    return "%s\t%f\n" % (gid, 100 * _calc_ovlp_ratio(_TE_OVLP_DB[tig], sp, ep))


def calc_gene_ovlp_te(gene_gff3, te_gffs, ovlp_stat, jobs=1):
    te_db = {}
    for te in te_gffs.split(","):
        with open_text(te, "r") as fin:
            for line in fin:
                if not line.strip() or line[:1] == "#":
                    continue
                data = line.strip().split()
                tig = data[0]
                sp = int(data[3])
                ep = int(data[4])
                if sp > ep:
                    sp, ep = ep, sp
                te_db.setdefault(tig, []).append([sp, ep])
    for tig in te_db:
        te_db[tig] = sorted(te_db[tig])

    with open_text(gene_gff3, "r") as fin:
        gene_lines = list(fin)
    results = run_parallel(
        _gene_te_ovlp_line,
        gene_lines,
        jobs,
        initializer=_init_te_ovlp_worker,
        initargs=(te_db,),
        chunksize=100,
    )
    with open_text(ovlp_stat, "w") as fout:
        fout.write("".join(results))


_EXON_INTRON_DB = None
_EXON_INTRON_SNP = False


def _init_exon_intron_worker(pos_db, snp_mode):
    global _EXON_INTRON_DB, _EXON_INTRON_SNP
    _EXON_INTRON_DB = pos_db
    _EXON_INTRON_SNP = snp_mode


def _classify_exon_intron_line_with_db(line, pos_db, snp_mode):
    if line[:1] == "#" or not line.strip():
        return ""
    data = line.strip().split()
    chrn = data[0]
    pos = int(data[1])
    if chrn not in pos_db:
        return ""
    found_name = None
    for name, info in pos_db[chrn].items():
        gene_range = info["gene"]
        if not gene_range:
            continue
        s_pos, e_pos = gene_range
        if s_pos <= pos <= e_pos:
            found_name = name
            break
    if found_name is None:
        return ""
    is_exon = any(s_pos <= pos <= e_pos for s_pos, e_pos in pos_db[chrn][found_name]["exon"])
    region = "exon" if is_exon else "intron"
    if snp_mode:
        return "%s\t%s\t\t%s\n" % (line.strip(), found_name, region)
    return "%s\t%s\t%d\t%s\n" % (chrn, found_name, pos, region)


def _classify_exon_intron_line(line):
    return _classify_exon_intron_line_with_db(line, _EXON_INTRON_DB, _EXON_INTRON_SNP)


def _classify_exon_intron(in_gff, in_file, out_file, snp_mode=False, jobs=1):
    t0 = time.time()
    pos_db = {}
    with open_text(in_gff, "r") as f_gff:
        for line in f_gff:
            if line[:1] == "#" or not line.strip():
                continue
            data = line.strip().split()
            chrn = data[0]
            s_pos = int(data[3])
            e_pos = int(data[4])
            name = data[8].split(";")[0].split("=")[1]
            if "G" in name:
                name = ".".join(name.split(".")[:2])
            else:
                name = name.split(".")[0]
            feature = data[2]
            chrom_db = pos_db.setdefault(chrn, {})
            if name not in chrom_db:
                chrom_db[name] = {"gene": (), "exon": []}
            if feature == "gene":
                chrom_db[name]["gene"] = (s_pos, e_pos)
            elif feature == "exon":
                chrom_db[name]["exon"].append((s_pos, e_pos))
            else:
                continue

    if jobs <= 1:
        with open_text(in_file, "r") as f_in, open_text(out_file, "w") as f_out:
            for line in f_in:
                result = _classify_exon_intron_line_with_db(line, pos_db, snp_mode)
                if result:
                    f_out.write(result)
    else:
        with open_text(in_file, "r") as f_in:
            lines = list(f_in)
        results = run_parallel(
            _classify_exon_intron_line,
            lines,
            jobs,
            initializer=_init_exon_intron_worker,
            initargs=(pos_db, snp_mode),
            chunksize=200,
        )
        with open_text(out_file, "w") as f_out:
            f_out.write("".join(result for result in results if result))
    emit("cost time " + str(time.time() - t0))


def register(subparsers):
    group = subparsers.add_parser("gff", help="GFF3 annotation file tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="gff subcommands")
    cmds.required = True

    p = cmds.add_parser("extract-genes", help="Extract gene intervals from GFF3 as BED by gene ID list (ID from first attribute)")
    p.add_argument("-l", "--list", required=True, help="File containing gene IDs")
    p.add_argument("-g", "--gff", required=True, help="Input GFF3 file")
    p.add_argument("-o", "--output", required=True, help="Output BED file")
    p.set_defaults(func=lambda a: extract_gene_from_gff(a.list, a.gff, a.output))

    p = cmds.add_parser("gene-regions", help="Extract gene intervals from GFF3 as BED by gene ID list (ID from second attribute)")
    p.add_argument("-l", "--list", required=True, help="File containing gene IDs")
    p.add_argument("-g", "--gff", required=True, help="Input GFF3 file")
    p.add_argument("-o", "--output", required=True, help="Output BED file")
    p.set_defaults(func=lambda a: get_genes_region_from_gff(a.list, a.gff, a.output))

    p = cmds.add_parser("filter-gff", help="Filter GFF3 features by a list of gene IDs/Names")
    p.add_argument("-i", "--input", required=True, help="Input GFF3 file")
    p.add_argument("-l", "--list", required=True, help="File containing gene IDs or Names")
    p.add_argument("-o", "--output", required=True, help="Output GFF3 file")
    p.set_defaults(func=lambda a: get_gff_with_list(a.input, a.list, a.output))

    p = cmds.add_parser("genes-in-range", help="Find genes whose overlap with BED intervals reaches a threshold")
    p.add_argument("-g", "--gff", required=True, help="Input GFF3 file")
    p.add_argument("-b", "--bed", required=True, help="Input BED file")
    p.add_argument("-o", "--output", required=True, help="Output file")
    p.add_argument("-t", "--threshold", required=True, type=float, help="Overlap threshold in percent (e.g. 50)")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: get_genes_from_range(a.gff, a.bed, a.output, a.threshold, a.jobs))

    p = cmds.add_parser("find-ovlp", help="Find overlapping gene regions on the same strand in GFF3")
    p.add_argument("-i", "--input", required=True, help="Input GFF3 file")
    p.add_argument("-o", "--output", required=True, help="Output BED file")
    p.set_defaults(func=lambda a: find_gff_ovlp_regions(a.input, a.output))

    p = cmds.add_parser("sort-gff3", help="Sort GFF3 by chromosome coordinates and rename gene/transcript/child feature IDs")
    p.add_argument("-p", "--prefix", required=True, help="Prefix for new IDs")
    p.add_argument("-i", "--input", required=True, help="Input GFF3 file")
    p.add_argument("-o", "--output", required=True, help="Output GFF3 file")
    p.set_defaults(func=lambda a: sort_gff3(a.prefix, a.input, a.output))

    p = cmds.add_parser("rename-id", help="Rename GFF gene IDs by coordinate order and update FASTA sequence IDs")
    p.add_argument("-p", "--prefix", required=True, help="Prefix for new IDs")
    p.add_argument("-i", "--input", required=True, help="Input GFF file")
    p.add_argument("-o", "--output", required=True, help="Output GFF file")
    p.add_argument("--in-fasta", required=True, help="Comma-separated input FASTA files")
    p.add_argument("--out-fasta", required=True, help="Comma-separated output FASTA files")
    p.add_argument("--rename-list", default="rename_list.txt", help="Output path for the old-to-new ID map, default rename_list.txt")
    p.set_defaults(
        func=lambda a: rename_id(a.prefix, a.input, a.output, a.in_fasta, a.out_fasta, a.rename_list)
    )

    p = cmds.add_parser("transfer-gff-agp", help="Transfer GFF3 coordinates to a new assembly using old and new AGP files")
    p.add_argument("-i", "--input", required=True, help="Input GFF3 file")
    p.add_argument("-a", "--old-agp", required=True, help="Old AGP file")
    p.add_argument("-b", "--new-agp", required=True, help="New AGP file")
    p.add_argument("-o", "--output", required=True, help="Output GFF3 file")
    p.set_defaults(func=lambda a: transfer_gff3_with_agp(a.input, a.old_agp, a.new_agp, a.output))

    p = cmds.add_parser("gene-te-ovlp", help="Calculate the fraction of each gene overlapping TE regions")
    p.add_argument("-g", "--gene-gff", required=True, help="Gene GFF3 file")
    p.add_argument("-t", "--te-gffs", required=True, help="Comma-separated TE GFF files")
    p.add_argument("-o", "--output", required=True, help="Output overlap table")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: calc_gene_ovlp_te(a.gene_gff, a.te_gffs, a.output, a.jobs))

    p = cmds.add_parser("vcf-exon-intron", help="Classify VCF positions as exon or intron using GFF3 annotations")
    p.add_argument("-g", "--gff", required=True, help="Input GFF3 file (supports .gz)")
    p.add_argument("-i", "--input", required=True, help="Input VCF file (supports .gz)")
    p.add_argument("-o", "--output", required=True, help="Output classification file (supports .gz)")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: _classify_exon_intron(a.gff, a.input, a.output, snp_mode=False, jobs=a.jobs))

    p = cmds.add_parser("snp-exon-intron", help="Classify SNP positions as exon or intron using GFF3 annotations (keep original line)")
    p.add_argument("-g", "--gff", required=True, help="Input GFF3 file (supports .gz)")
    p.add_argument("-i", "--input", required=True, help="Input SNP file (supports .gz)")
    p.add_argument("-o", "--output", required=True, help="Output classification file (supports .gz)")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: _classify_exon_intron(a.gff, a.input, a.output, snp_mode=True, jobs=a.jobs))
