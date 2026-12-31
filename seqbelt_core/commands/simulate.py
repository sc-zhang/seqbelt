"""Genome and sequence simulation utilities."""
import copy
import random

from ..io import open_text, read_fasta
from ..message import emit


# ---------- SimSID: simulate SNPs, insertions, and deletions ----------

def _sid_read_fasta(input_fasta):
    fasta_db = {}
    rid = ""
    seq = ""
    with open_text(input_fasta, "r") as f_in:
        for line in f_in:
            if line[:1] == ">":
                if seq != "":
                    fasta_db[rid] = seq
                rid = line.strip()[1:]
                seq = ""
            else:
                seq += line.strip()
    fasta_db[rid] = seq
    pos_db = {chrn: [1] * len(fasta_db[chrn]) for chrn in fasta_db}
    return fasta_db, pos_db


def _gen_seq(seq_len):
    nuc_type = ["A", "T", "G", "C"]
    return "".join(nuc_type[random.randint(0, 3)] for _ in range(seq_len))


def _gen_del_regions(fasta_db, pos_db, del_ratio, del_length, is_random, is_verbose):
    del_regions = {}
    for chrn in fasta_db:
        chr_len = len(fasta_db[chrn])
        avg_del_len = int(del_length / 2) if is_random else del_length
        cnt_del = int(chr_len * del_ratio / avg_del_len)
        emit("%s\tdelections count: %d" % (chrn, cnt_del))
        del_regions[chrn] = []
        for i in range(cnt_del):
            if is_verbose:
                emit("Generating: %d" % (i + 1))
            cur_del_len = random.randint(1, del_length) if is_random else del_length
            sp = random.randint(0, chr_len - cur_del_len)
            ep = sp + cur_del_len
            while pos_db[chrn][sp] == 0 or pos_db[chrn][ep - 1] == 0:
                sp = random.randint(0, chr_len - cur_del_len)
                ep = sp + cur_del_len
            del_regions[chrn].append([sp, ep])
            for j in range(sp, ep):
                pos_db[chrn][j] = 0
    for chrn in del_regions:
        del_regions[chrn] = sorted(del_regions[chrn])
    return del_regions


def _gen_ins_pos_seqs(fasta_db, pos_db, ins_ratio, ins_length, is_random, is_verbose):
    ins_list = {}
    ins_seqs = {}
    for chrn in fasta_db:
        chr_len = len(fasta_db[chrn])
        avg_ins_len = int(ins_length / 2) if is_random else ins_length
        cnt_ins = int(chr_len * ins_ratio / avg_ins_len)
        emit("%s\tinsertions count: %d" % (chrn, cnt_ins))
        ins_list[chrn] = []
        ins_seqs[chrn] = []
        for i in range(cnt_ins):
            if is_verbose:
                emit("Generating: %d" % (i + 1))
            cur_ins_len = random.randint(1, ins_length) if is_random else ins_length
            pos = random.randint(0, chr_len - 1)
            while pos_db[chrn][pos] == 0:
                pos = random.randint(0, chr_len - 1)
            ins_list[chrn].append(pos)
            pos_db[chrn][pos] = 0
            ins_seqs[chrn].append(_gen_seq(cur_ins_len))
    return ins_list, ins_seqs


def _gen_snp_pos(fasta_db, pos_db, snp_ratio, is_verbose):
    snp_seq = {}
    snp_pos = {}
    nuc_type = ["A", "T", "G", "C"]
    for chrn in fasta_db:
        snp_seq[chrn] = []
        snp_pos[chrn] = []
        chr_len = len(fasta_db[chrn])
        cnt_snp = int(chr_len * snp_ratio)
        emit("%s\tSNPs count: %d" % (chrn, cnt_snp))
        for i in range(cnt_snp):
            if is_verbose:
                emit("Generating: %d" % (i + 1))
            pos = random.randint(0, chr_len - 1)
            while pos_db[chrn][pos] == 0:
                pos = random.randint(0, chr_len - 1)
            snp = nuc_type[random.randint(0, 3)]
            while snp == fasta_db[chrn][pos]:
                snp = nuc_type[random.randint(0, 3)]
            snp_seq[chrn].append(snp)
            snp_pos[chrn].append(pos)
            pos_db[chrn][pos] = 0
    return snp_pos, snp_seq


def sim_sid(snp_ratio, ins_ratio, del_ratio, ins_length, del_length, is_random, is_verbose, input_fasta, out_prefix):
    emit(
        "SNP Ratio = %.2f%%\nINS Ratio = %.2f%%\nDEL Ratio = %.2f%%\n"
        "INS Length = %d\nDEL Length = %d\nRandom: %s\nVerbose: %s\n"
        "Input file: %s\nOut prefix: %s"
        % (
            snp_ratio * 100, ins_ratio * 100, del_ratio * 100,
            ins_length, del_length, is_random, is_verbose, input_fasta, out_prefix,
        )
    )
    random.seed()
    emit("Reading fasta")
    fasta_db, pos_db = _sid_read_fasta(input_fasta)
    emit("Generating deletions")
    del_regions = _gen_del_regions(fasta_db, pos_db, del_ratio, del_length, is_random, is_verbose)
    emit("Generating insertions")
    ins_pos, ins_seq = _gen_ins_pos_seqs(fasta_db, pos_db, ins_ratio, ins_length, is_random, is_verbose)
    emit("Generating SNPs")
    snp_pos, snp_seq = _gen_snp_pos(fasta_db, pos_db, snp_ratio, is_verbose)

    emit("Writing infomations")
    with open_text(out_prefix + "_snps.txt", "w") as f_snp:
        f_snp.write("Chromosome\tPosition\tOrigin\tNew\n")
        write_strings = []
        for chrn in sorted(fasta_db):
            for i in range(len(snp_pos[chrn])):
                pos = snp_pos[chrn][i]
                write_strings.append([chrn, pos + 1, fasta_db[chrn][pos], snp_seq[chrn][i]])
        for row in sorted(write_strings):
            f_snp.write("\t".join(map(str, row)) + "\n")

    with open_text(out_prefix + "_indel.txt", "w") as f_indel:
        f_indel.write("Chromosome\tPosition\tOrigin\tNew\n")
        write_strings = []
        for chrn in sorted(fasta_db):
            for i in range(len(del_regions[chrn])):
                sp, ep = del_regions[chrn][i]
                write_strings.append([chrn, sp + 1, fasta_db[chrn][sp:ep], "[]"])
        for chrn in sorted(fasta_db):
            for i in range(len(ins_pos[chrn])):
                pos = ins_pos[chrn][i]
                write_strings.append([chrn, pos + 1, "[]", ins_seq[chrn][i]])
        for row in sorted(write_strings):
            f_indel.write("\t".join(map(str, row)) + "\n")

    emit("Writing fasta")
    with open_text(out_prefix + "_sim.fasta", "w") as f_sim:
        for chrn in sorted(fasta_db):
            new_seq = list(fasta_db[chrn])
            for i in range(len(snp_pos[chrn])):
                new_seq[snp_pos[chrn][i]] = snp_seq[chrn][i]
            for i in range(len(ins_pos[chrn])):
                new_seq[ins_pos[chrn][i]] = ins_seq[chrn][i] + new_seq[ins_pos[chrn][i]]
            for i in range(len(del_regions[chrn])):
                for j in range(del_regions[chrn][i][0], del_regions[chrn][i][1]):
                    new_seq[j] = ""
            f_sim.write(">%s\n%s\n" % (chrn, "".join(new_seq)))
    emit("Success")


# ---------- SimContigs: simulate genome fragmentation into contigs ----------

def _parse_size(value):
    s = str(value).lower()
    s = s.replace("m", "000000")
    s = s.replace("k", "000")
    return int(s)


def _contigs_read_fasta(in_fasta):
    fasta_db = {}
    for rid, seq in read_fasta(in_fasta, header="full"):
        fasta_db[rid] = seq
    return fasta_db


def _gen_ctg_len(fasta_len_db, cnt_lower_db, cnt_higher_db, n50, min_len, max_len):
    ctg_len_db = {}
    for chrn in cnt_lower_db:
        ctg_len_db[chrn] = []
        total_lower = 0
        total_higher = 0
        total_len = 0
        fasta_len = fasta_len_db[chrn]
        for _ in range(cnt_lower_db[chrn]):
            tmp_len = random.randint(min_len, n50)
            total_lower += tmp_len
            if total_lower > fasta_len // 2:
                break
            ctg_len_db[chrn].append(tmp_len)
            total_len += tmp_len
        for _ in range(cnt_higher_db[chrn]):
            tmp_len = random.randint(n50, max_len)
            total_higher += tmp_len
            if total_higher > fasta_len // 2:
                break
            ctg_len_db[chrn].append(tmp_len)
            total_len += tmp_len
        cnt_n50 = int((fasta_len - total_len) / n50)
        for _ in range(cnt_n50):
            tmp_len = random.randint(int(n50 - n50 * 0.1), int(n50 + n50 * 0.1))
            total_len += tmp_len
            if total_len > fasta_len:
                total_len -= tmp_len
                break
            ctg_len_db[chrn].append(tmp_len)
        ctg_len_db[chrn].append(fasta_len - total_len)
    return ctg_len_db


def _gen_ctg_regions(fasta_len_db, ctg_len_db):
    ctg_regions_db = {}
    for chrn in fasta_len_db:
        ctg_regions_db[chrn] = []
        ctg_len_list = copy.deepcopy(ctg_len_db[chrn])
        cnt_ctg = len(ctg_len_list)
        last_pos = 0
        for _ in range(cnt_ctg):
            index = random.randint(0, cnt_ctg - 1)
            ctg_regions_db[chrn].append([last_pos, last_pos + ctg_len_list[index]])
            last_pos += ctg_len_list[index]
            del ctg_len_list[index]
            cnt_ctg -= 1
    return ctg_regions_db


def sim_contigs(in_fasta, out_fasta, n50, min_len, max_len):
    random.seed()
    emit("Reading fasta")
    fasta_db = _contigs_read_fasta(in_fasta)
    fasta_len_db = {}
    cnt_lower_db = {}
    cnt_higher_db = {}
    for chrn in fasta_db:
        fasta_len_db[chrn] = len(fasta_db[chrn])
        cnt_lower_db[chrn] = int(fasta_len_db[chrn] / (min_len + n50))
        cnt_higher_db[chrn] = int(fasta_len_db[chrn] / (max_len + n50))

    emit("\nGenerating contigs")
    ctg_len_db = _gen_ctg_len(fasta_len_db, cnt_lower_db, cnt_higher_db, n50, min_len, max_len)
    ctg_regions_db = _gen_ctg_regions(fasta_len_db, ctg_len_db)

    emit("\nStatistics")
    for chrn in sorted(fasta_db):
        emit("\tChromosome:\t%s" % chrn)
        emit("\tChromosome size:\t%d" % fasta_len_db[chrn])
        emit("\tContig counts:\t%d" % len(ctg_len_db[chrn]))
        tmp_len = 0
        n50_len = 0
        for ctg_len in sorted(ctg_len_db[chrn], reverse=True):
            tmp_len += ctg_len
            if tmp_len >= fasta_len_db[chrn] // 2 and n50_len == 0:
                n50_len = ctg_len
        emit("\tContig total size:\t%d" % tmp_len)
        emit("\tN50 size:\t%d\n" % n50_len)

    emit("\nWriting contigs")
    with open_text(out_fasta, "w") as f_out:
        base = 100
        for chrn in sorted(fasta_db):
            for region in ctg_regions_db[chrn]:
                s = region[0]
                e = region[1]
                ctg_name = "tig%07d" % base
                f_out.write(
                    ">%s %s %d:%d length=%d\n%s\n"
                    % (ctg_name, chrn, s + 1, e + 1, e - s + 1, fasta_db[chrn][s:e])
                )
                base += 100
    emit("\nFinished")


# ---------- SimCollapse: simulate collapsing homologous contigs ----------

def _collapse_read_fasta(in_fasta):
    fasta_db = {}
    total_len = 0
    with open_text(in_fasta, "r") as f_in:
        rid = ""
        seq = ""
        for line in f_in:
            if line[:1] == ">":
                if seq != "":
                    fasta_db[rid] = seq
                rid = line.strip()[1:].split()[0]
                seq = ""
            else:
                seq += line.strip()
                total_len += len(line.strip())
    fasta_db[rid] = seq
    return fasta_db, total_len


def _collapse_read_blast(in_blast, prefix_list):
    blast_db = {}
    with open_text(in_blast, "r") as f_blast:
        for line in f_blast:
            if not line.strip():
                continue
            data = line.strip().split()
            query_id = data[0]
            target_id = data[1]
            identity = float(data[2])
            query_region = list(map(int, [data[6], data[7]]))
            target_region = list(map(int, [data[8], data[9]]))
            if query_id not in blast_db:
                blast_db[query_id] = [target_id, identity, query_region, target_region]
            elif identity > blast_db[query_id][1]:
                blast_db[query_id] = [target_id, identity, query_region, target_region]

    mapping = {}
    all_contig_list = []
    for query_id, best in blast_db.items():
        target_id = best[0]
        mapping[prefix_list[0] + "-" + query_id] = prefix_list[1] + "-" + target_id
        mapping[prefix_list[1] + "-" + target_id] = prefix_list[0] + "-" + query_id
        all_contig_list.append(prefix_list[0] + "-" + query_id)
        all_contig_list.append(prefix_list[1] + "-" + target_id)
    return mapping, all_contig_list


def sim_collapse(a_fasta, b_fasta, out_fa, blast_file, prefix_list, collapse):
    emit("Reading first contig file")
    fasta_dba, len_a = _collapse_read_fasta(a_fasta)
    emit("Reading second contig file")
    fasta_dbb, len_b = _collapse_read_fasta(b_fasta)

    len_db = {}
    for cid in fasta_dba:
        len_db[prefix_list[0] + "-" + cid] = len(fasta_dba[cid])
    for cid in fasta_dbb:
        len_db[prefix_list[1] + "-" + cid] = len(fasta_dbb[cid])

    emit("Reading blast file")
    mapping, all_contig_list = _collapse_read_blast(blast_file, prefix_list)
    collapse_len = int((len_a + len_b) * collapse)
    emit("Total collapse size expected: %d" % collapse_len)

    remove_list = {}
    emit("Removing collapse regions")
    remove_len = 0
    while collapse_len > 0:
        index = random.randint(0, len(all_contig_list) - 1)
        name = all_contig_list[index]
        while mapping[name] not in all_contig_list:
            index = random.randint(0, len(all_contig_list) - 1)
            name = all_contig_list[index]
        repeat_cnt = 0
        is_last = False
        while mapping[name] not in all_contig_list or len_db[name] > collapse_len:
            if repeat_cnt > 50:
                is_last = True
                break
            if len_db[name] > collapse_len:
                repeat_cnt += 1
            index = random.randint(0, len(all_contig_list) - 1)
            name = all_contig_list[index]
        if is_last:
            break
        pre, ctg = name.split("-", 1)
        collapse_len -= len_db[name]
        remove_len += len_db[name]
        remove_list.setdefault(pre, []).append(ctg)
        all_contig_list.remove(name)
        all_contig_list.remove(mapping[name])
    emit("Total collapse size removed: %d" % remove_len)

    emit("Writing result")
    with open_text(out_fa, "w") as f_out:
        for pre, fasta_db in ((prefix_list[0], fasta_dba), (prefix_list[1], fasta_dbb)):
            removed = set(remove_list.get(pre, []))
            for cid, seq in fasta_db.items():
                if cid not in removed:
                    f_out.write(">%s_%s\n%s\n" % (pre, cid, seq))
    emit("Success")


def register(subparsers):
    group = subparsers.add_parser("simulate", help="Genome and sequence simulation tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="simulate subcommands")
    cmds.required = True

    p = cmds.add_parser("sim-sid", help="Simulate SNPs, insertions, and deletions and output variant tables plus simulated FASTA")
    p.add_argument("-r", "--ref", required=True, help="Reference genome FASTA file")
    p.add_argument("-o", "--out", required=True, help="Output file prefix")
    p.add_argument("-s", "--snp", type=float, default=0.01, help="SNP percentage, default 0.01")
    p.add_argument("-i", "--insertion", type=float, default=0.01, help="Insertion percentage, default 0.01")
    p.add_argument("-d", "--deletion", type=float, default=0.01, help="Deletion percentage, default 0.01")
    p.add_argument("--insert-length", type=int, default=10, help="Maximum insertion length, default 10")
    p.add_argument("--delete-length", type=int, default=10, help="Maximum deletion length, default 10")
    p.add_argument("--random-length", action="store_true", help="Use random indel lengths")
    p.add_argument("-v", "--verbose", action="store_true", help="Print detailed progress messages")
    p.set_defaults(
        func=lambda a: sim_sid(
            a.snp / 100.0, a.insertion / 100.0, a.deletion / 100.0,
            a.insert_length, a.delete_length, a.random_length, a.verbose, a.ref, a.out,
        )
    )

    p = cmds.add_parser("sim-contigs", help="Simulate genome fragmentation into contigs with a target N50 and length range")
    p.add_argument("-i", "--input", required=True, help="Input genome FASTA file")
    p.add_argument("-o", "--output", required=True, help="Output simulated contig FASTA file")
    p.add_argument("--min", dest="min_len", default="15k", help="Minimum contig length, default 15k")
    p.add_argument("--max", dest="max_len", default="5m", help="Maximum contig length, default 5m")
    p.add_argument("-n", "--n50", default="500k", help="Target N50 size, default 500k")
    p.set_defaults(
        func=lambda a: sim_contigs(
            a.input, a.output, _parse_size(a.n50), _parse_size(a.min_len), _parse_size(a.max_len)
        )
    )

    p = cmds.add_parser("sim-collapse", help="Simulate collapsing homologous contig regions based on BLAST results")
    p.add_argument("-a", "--a-contigs", required=True, help="First contig FASTA file")
    p.add_argument("-b", "--b-contigs", required=True, help="Second contig FASTA file")
    p.add_argument("-p", "--prefix", required=True, help="Comma-separated prefixes for the two contig sets, e.g. HA,HB")
    p.add_argument("-o", "--output", required=True, help="Output simulated FASTA file")
    p.add_argument("-s", "--blast", required=True, help="BLAST format 6 file (first set as query, second set as database)")
    p.add_argument("-c", "--collapse", type=float, default=10, help="Collapse percentage, default 10")
    p.set_defaults(
        func=lambda a: sim_collapse(
            a.a_contigs, a.b_contigs, a.output, a.blast, a.prefix.split(","), a.collapse / 100.0
        )
    )
