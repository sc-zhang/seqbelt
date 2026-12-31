"""Synteny and comparative genomics utilities."""
import bisect
import re

from ..io import open_text
from ..message import emit
from ..parallel import add_jobs_argument, run_parallel


def _anchorwave_alignment_lines(item):
    chrs, seqs = item
    seq_len = len(seqs[0])
    ref_pos = 0
    qry_pos = 0
    var_info = []
    for i in range(seq_len):
        ref_base = seqs[0][i]
        qry_base = seqs[1][i]
        if ref_base == "-":
            var_info.append([ref_pos, qry_pos, "INS"])
            qry_pos += 1
        elif qry_base == "-":
            var_info.append([ref_pos, qry_pos, "DEL"])
            ref_pos += 1
        elif ref_base != qry_base:
            var_info.append([ref_pos, qry_pos, "SNP"])
            ref_pos += 1
            qry_pos += 1
        else:
            ref_pos += 1
            qry_pos += 1
    lines = []
    if var_info:
        merge_info = [[
            var_info[0][0], var_info[0][0],
            var_info[0][1], var_info[0][1],
            var_info[0][2],
        ]]
        for idx in range(1, len(var_info)):
            cur = var_info[idx]
            if cur[2] == merge_info[-1][4]:
                is_continue = False
                if cur[0] == merge_info[-1][1] + 1:
                    merge_info[-1][1] = cur[0]
                    is_continue = True
                if cur[1] == merge_info[-1][3] + 1:
                    merge_info[-1][3] = cur[1]
                    is_continue = True
                if not is_continue:
                    merge_info.append([cur[0], cur[0], cur[1], cur[1], cur[2]])
            else:
                merge_info.append([cur[0], cur[0], cur[1], cur[1], cur[2]])
        for rsp, rep, qsp, qep, var_type in merge_info:
            lines.append(
                "%s\t%d\t%d\t%s\t%d\t%d\t%s\n"
                % (chrs[0], rsp + 1, rep + 1, chrs[1], qsp + 1, qep + 1, var_type)
            )
    return lines


def convert_anchorwave(in_file, out_file, jobs=1):
    with open_text(in_file, "r") as fin, open_text(out_file, "w") as fout:
        fout.write("#Ref\tStart\tEnd\tQuery\tStart\tEnd\tType\n")
        chrs = []
        tmp = []
        if jobs <= 1:
            for line in fin:
                if not line.strip() or line[0] in "#a":
                    continue
                data = line.strip().split()
                chrs.append(data[1])
                tmp.append(data[6])
                if len(tmp) == 2:
                    fout.write("".join(_anchorwave_alignment_lines((chrs, tmp))))
                    chrs = []
                    tmp = []
        else:
            pairs = []
            for line in fin:
                if not line.strip() or line[0] in "#a":
                    continue
                data = line.strip().split()
                chrs.append(data[1])
                tmp.append(data[6])
                if len(tmp) == 2:
                    pairs.append((chrs, tmp))
                    chrs = []
                    tmp = []
            for result in run_parallel(_anchorwave_alignment_lines, pairs, jobs):
                fout.write("".join(result))


def convert_collinearity_from_mcscanx(in_col, in_gff, out_txt):
    id_db = {}
    with open_text(in_gff, "r") as f_gff:
        for line in f_gff:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if len(data) < 4:
                continue
            # MCScanX four-column GFF format: chromosome, gene ID, start, end
            id_db[data[1]] = data[0][:2] + "Chr" + data[0][2:] + "\t" + data[2] + "\t" + data[3] + "\n"

    i = 0
    with open_text(in_col, "r") as f_col, open_text(out_txt, "w") as f_out:
        for line in f_col:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split("\t")
            if len(data) < 3:
                continue
            id_1 = data[1]
            id_2 = data[2]
            if id_1 not in id_db or id_2 not in id_db:
                continue
            f_out.write("link" + str(i) + "\t" + id_db[id_1])
            f_out.write("link" + str(i) + "\t" + id_db[id_2])
            i += 1


def convert_simple_for_circos(in_simple, in_gff3_files, out_link):
    id_db = {}
    for in_gff3 in in_gff3_files.split(","):
        with open_text(in_gff3, "r") as fin:
            for line in fin:
                if not line.strip() or line[:1] == "#":
                    continue
                data = line.strip().split()
                if data[2] != "gene":
                    continue
                chrn = data[0]
                sp = int(data[3])
                ep = int(data[4])
                if "Name" in data[8]:
                    gid = re.findall(r"Name=(.*)", data[8])[0].split(";")[0]
                else:
                    gid = re.findall(r"ID=(.*)", data[8])[0].split(";")[0]
                id_db[gid] = [chrn, sp, ep]

    with open_text(in_simple, "r") as fin, open_text(out_link, "w") as fout:
        for line in fin:
            data = line.strip().split()
            if not data:
                continue
            achrn = id_db[data[0]][0]
            asp = min(id_db[data[0]][1], id_db[data[1]][1])
            aep = max(id_db[data[0]][2], id_db[data[1]][2])
            bchrn = id_db[data[2]][0]
            bsp = min(id_db[data[2]][1], id_db[data[3]][1])
            bep = max(id_db[data[2]][2], id_db[data[3]][2])
            fout.write("%s\t%d\t%d\t%s\t%d\t%d\n" % (achrn, asp, aep, bchrn, bsp, bep))


def _merge_intervals_inclusive(intervals):
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1]:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged


def remove_region_by_blast(blast_files, chr_len_file, out_bed):
    chr_len_db = {}
    with open_text(chr_len_file, "r") as f_in:
        for line in f_in:
            if line.strip():
                data = line.strip().split()
                chr_len_db[data[0]] = int(data[1])

    out_region = {}
    is_first = True
    for blast_file in blast_files:
        blast_region = {}
        with open_text(blast_file, "r") as f_in:
            for line in f_in:
                if not line.strip():
                    continue
                data = line.strip().split()
                chrn = data[1]
                s = int(data[8])
                e = int(data[9])
                if s > e:
                    s, e = e, s
                blast_region.setdefault(chrn, []).append([s, e])
        if is_first:
            # The first BLAST file defines initial regions to remove; keep the chromosome complement.
            for chrn, regions in blast_region.items():
                merged = _merge_intervals_inclusive(regions)
                temp_region = [0]
                for s, e in merged:
                    temp_region.append(s - 1)
                    temp_region.append(e + 1)
                temp_region.append(chr_len_db[chrn] - 1)
                out_region[chrn] = [
                    [temp_region[i], temp_region[i + 1]]
                    for i in range(0, len(temp_region), 2)
                ]
            is_first = False
        else:
            # Subtract additional regions from the currently retained intervals using later BLAST files.
            for chrn, regions in blast_region.items():
                if chrn not in out_region:
                    continue
                kept = out_region[chrn]
                for s, e in regions:
                    new_kept = []
                    for a, b in kept:
                        if b < s or a > e:
                            new_kept.append([a, b])
                        else:
                            if a < s:
                                new_kept.append([a, s - 1])
                            if b > e:
                                new_kept.append([e + 1, b])
                    kept = new_kept
                out_region[chrn] = kept

    with open_text(out_bed, "w") as f_out:
        for chrn in out_region:
            for region in sorted(out_region[chrn]):
                f_out.write("%s\t%d\t%d\n" % (chrn, region[0], region[1]))


def modify_geno_with_mummer_snp(in_geno, in_snp, col, out_geno):
    snp_db = {}
    with open_text(in_snp, "r") as f_in:
        for line in f_in:
            data = line.strip().split()
            if not data or not data[0].isdigit():
                continue
            chrn = data[-1]
            pos = int(data[3])
            allele = data[1].replace(".", "N")
            snp_db.setdefault(chrn, {})[pos] = allele + "/" + allele

    cnt_ovlp_snp = 0
    with open_text(in_geno, "r") as f_in, open_text(out_geno, "w") as f_out:
        for line in f_in:
            if line[:1] == "#":
                f_out.write(line)
                continue
            data = line.strip().split()
            if not data:
                f_out.write(line)
                continue
            for i in range(len(data)):
                if i == col:
                    chr_snp = snp_db.get(data[0], {})
                    pos = int(data[1])
                    if pos in chr_snp:
                        cnt_ovlp_snp += 1
                        f_out.write(chr_snp[pos])
                    else:
                        f_out.write(data[i])
                else:
                    f_out.write(data[i])
                if i < len(data) - 1:
                    f_out.write("\t")
            f_out.write("\n")
    emit(cnt_ovlp_snp)


def _lis(arr):
    min_num = [-1]
    for n in arr:
        k = bisect.bisect_left(min_num, n)
        if len(min_num) == k:
            min_num.append(n)
        else:
            min_num[k] = n
    return len(min_num) - 1


_EVAL_REF_DB = None
_EVAL_REF_LIST = None
_EVAL_QRY_DB = None


def _init_eval_synteny_worker(ref_db, ref_list, qry_db):
    global _EVAL_REF_DB, _EVAL_REF_LIST, _EVAL_QRY_DB
    _EVAL_REF_DB = ref_db
    _EVAL_REF_LIST = ref_list
    _EVAL_QRY_DB = qry_db


def _eval_synteny_worker(qchr):
    qry_genes = _EVAL_QRY_DB[qchr]
    max_score = 0
    max_lis_val = 0
    max_gene_cnt = 0
    max_chr = ""
    for rchr in _EVAL_REF_LIST:
        ref_genes = _EVAL_REF_DB[rchr]
        ref_idx_db = {gid: idx for idx, gid in enumerate(ref_genes)}
        region_order_list = [ref_idx_db[gid] for gid in qry_genes if gid in ref_idx_db]
        chr_gene_cnt = (len(ref_genes) + len(qry_genes)) / 2.0
        if chr_gene_cnt == 0:
            continue
        lis_value = max(_lis(region_order_list), _lis(region_order_list[::-1]))
        score = lis_value * 100.0 / chr_gene_cnt
        if score > max_score:
            max_lis_val = lis_value
            max_gene_cnt = chr_gene_cnt
            max_score = score
            max_chr = rchr
    return qchr, max_chr, max_score, max_lis_val, max_gene_cnt


def eval_synteny(ref_file, qry_file, jobs=1):
    emit("Loading bed files")
    ref_db = {}
    qry_db = {}
    ref_list = []
    qry_list = []
    with open_text(ref_file, "r") as fin:
        for line in fin:
            if not line.strip():
                continue
            data = line.strip().split()
            chrn = data[0]
            gid = data[3]
            if chrn not in ref_db:
                ref_db[chrn] = []
                ref_list.append(chrn)
            ref_db[chrn].append(gid)
    with open_text(qry_file, "r") as fin:
        for line in fin:
            if not line.strip():
                continue
            data = line.strip().split()
            chrn = data[0]
            gid = data[3]
            if chrn not in qry_db:
                qry_db[chrn] = []
                qry_list.append(chrn)
            qry_db[chrn].append(gid)

    emit("Comparing")
    results = run_parallel(
        _eval_synteny_worker,
        qry_list,
        jobs,
        initializer=_init_eval_synteny_worker,
        initargs=(ref_db, ref_list, qry_db),
    )
    total_lis_values = 0
    total_gene_cnt = 0
    emit("Result")
    for qchr, max_chr, max_score, max_lis_val, max_gene_cnt in results:
        emit("%s match %s: %.4f%%" % (qchr, max_chr, max_score))
        total_lis_values += max_lis_val
        total_gene_cnt += max_gene_cnt
    if total_gene_cnt:
        emit("Total: %.4f%%" % (total_lis_values * 100.0 / total_gene_cnt))


def register(subparsers):
    group = subparsers.add_parser("synteny", help="Synteny and comparative genomics tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="synteny subcommands")
    cmds.required = True

    p = cmds.add_parser("anchorwave", help="Convert AnchorWave MAF alignments into a table of SNP/INS/DEL intervals")
    p.add_argument("-i", "--input", required=True, help="Input MAF file")
    p.add_argument("-o", "--output", required=True, help="Output tabular file")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: convert_anchorwave(a.input, a.output, a.jobs))

    p = cmds.add_parser("mcscanx-circos", help="Convert MCScanX collinearity output to Circos link format")
    p.add_argument("-c", "--collinearity", required=True, help="MCScanX collinearity file")
    p.add_argument("-g", "--gff", required=True, help="MCScanX four-column GFF file")
    p.add_argument("-o", "--output", required=True, help="Output Circos link file")
    p.set_defaults(func=lambda a: convert_collinearity_from_mcscanx(a.collinearity, a.gff, a.output))

    p = cmds.add_parser("simple-circos", help="Convert a JCVI simple file and GFF3 files to Circos link format")
    p.add_argument("-s", "--simple", required=True, help="JCVI simple file")
    p.add_argument("-g", "--gffs", required=True, help="Comma-separated GFF3 files")
    p.add_argument("-o", "--output", required=True, help="Output Circos link file")
    p.set_defaults(func=lambda a: convert_simple_for_circos(a.simple, a.gffs, a.output))

    p = cmds.add_parser("remove-region-blast", help="Subtract BLAST hit intervals from chromosomes and output remaining BED regions")
    p.add_argument("-b", "--blast", required=True, help="Comma-separated BLAST format 6 files")
    p.add_argument("-l", "--chr-len", required=True, help="Chromosome length file (two columns: chr len)")
    p.add_argument("-o", "--output", required=True, help="Output BED file")
    p.set_defaults(func=lambda a: remove_region_by_blast(a.blast.split(","), a.chr_len, a.output))

    p = cmds.add_parser("modify-geno", help="Replace genotypes in a selected geno column using MUMmer show-snps output")
    p.add_argument("-g", "--geno", required=True, help="Input geno file")
    p.add_argument("-s", "--snp", required=True, help="MUMmer show-snps output file")
    p.add_argument("-c", "--col", required=True, type=int, help="0-based index of the column to replace")
    p.add_argument("-o", "--output", required=True, help="Output geno file")
    p.set_defaults(func=lambda a: modify_geno_with_mummer_snp(a.geno, a.snp, a.col, a.output))

    p = cmds.add_parser("eval-synteny", help="Evaluate synteny between query and reference genomes using LIS over BED gene order")
    p.add_argument("-r", "--ref", required=True, help="Reference BED file")
    p.add_argument("-q", "--qry", required=True, help="Query BED file")
    add_jobs_argument(p)
    p.set_defaults(func=lambda a: eval_synteny(a.ref, a.qry, a.jobs))
