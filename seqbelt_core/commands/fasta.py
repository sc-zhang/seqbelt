"""FASTA/FASTQ/GenBank/AGP sequence file utilities."""
import os
from enum import Enum

from ..io import open_text, read_fasta
from ..message import emit
from ..parallel import add_jobs_argument, run_parallel
from ..sequence import revcomp


def _make_dir(path):
    if path and not os.path.isdir(path):
        os.makedirs(path, exist_ok=True)


# ---------- Basic sequence QC and statistics ----------

def _gap_cnt_record(item):
    rid, seq = item
    gap_cnt = 0
    last_base = ""
    for base in seq.lower():
        if base == "n" and last_base != "n":
            gap_cnt += 1
        last_base = base
    return "%s\t%d" % (rid, gap_cnt), gap_cnt


def calc_gap_cnt_records(records, jobs=1):
    """Count contiguous N gaps in each sequence and return formatted lines."""
    results = run_parallel(_gap_cnt_record, records, jobs, chunksize=1)
    total_cnt = sum(cnt for _, cnt in results)
    lines = [line for line, _ in results]
    lines.append("Total\t%d" % total_cnt)
    return lines


def get_chr_len_info(in_fasta, is_chr_only=False):
    lengths = {}
    for rid, seq in read_fasta(in_fasta, header="first"):
        lengths[rid] = len(seq)
    rows = []
    for rid in sorted(lengths):
        if is_chr_only and rid[:3].lower() != "chr":
            continue
        rows.append("%s\t%d" % (rid, lengths[rid]))
    return rows


_START_CODON = {"ATG"}
_STOP_CODON = {"TAG", "TAA", "TGA"}


def _filter_cds_record(item):
    rid, seq = item
    if (len(seq) % 3 != 0) or (seq[:3] not in _START_CODON) or (seq[-3:] not in _STOP_CODON):
        return ">%s\n%s\n" % (rid, seq)
    return ""


def filter_cds_records(in_cds, out_cds, jobs=1):
    """Write CDS records failing validation (length, start codon, or stop codon)."""
    cds_db = {}
    for rid, seq in read_fasta(in_cds, header="first", upper=True):
        cds_db[rid] = seq
    items = [(rid, cds_db[rid]) for rid in sorted(cds_db)]
    chunks = run_parallel(_filter_cds_record, items, jobs, chunksize=50)
    with open_text(out_cds, "w") as fout:
        fout.write("".join(chunks))


class CDS_Type(Enum):
    VALID = 1
    LENGTH_ERROR = 2
    MISSING_START_CODON = 3
    MISSING_STOP_CODON = 4
    EARLY_STOP_CODON = 5


def _check_cds_status(seq):
    if len(seq) % 3 != 0:
        return CDS_Type.LENGTH_ERROR
    if seq[:3] not in _START_CODON:
        return CDS_Type.MISSING_START_CODON
    if seq[-3:] not in _STOP_CODON:
        return CDS_Type.MISSING_STOP_CODON
    for _ in range(3, len(seq) - 3, 3):
        if seq[_:_ + 3] in _STOP_CODON:
            return CDS_Type.EARLY_STOP_CODON
    return CDS_Type.VALID


def _check_cds_record(item):
    gid, seq = item
    return gid, _check_cds_status(seq).value


def check_cds_summary(in_cds, is_detail=False, jobs=1):
    cds_db = {}
    for rid, seq in read_fasta(in_cds, header="first", upper=True):
        cds_db[rid] = seq
    results = run_parallel(_check_cds_record, list(cds_db.items()), jobs, chunksize=50)
    detail_db = {gid: CDS_Type(value) for gid, value in results}

    summary_info = [0, 0, 0, 0, 0]
    for status in detail_db.values():
        summary_info[status.value - 1] += 1

    out_info = [
        "# Summary",
        "Valid:               %d" % summary_info[0],
        "Length error:        %d" % summary_info[1],
        "Missing start codon: %d" % summary_info[2],
        "Missing stop codon:  %d" % summary_info[3],
        "Early stop codon:    %d" % summary_info[4],
    ]
    if is_detail:
        out_info.append("")
        out_info.append("# Error detail")
        for gid in sorted(detail_db):
            if detail_db[gid] != CDS_Type.VALID:
                out_info.append("%s: %s" % (gid, detail_db[gid].name))
    return "\n".join(out_info)


def seq_stat_info(in_file):
    def read_fasta_lens():
        seq_len = []
        with open_text(in_file, "r") as fin:
            for line in fin:
                if line[:1] == ">":
                    seq_len.append(0)
                elif seq_len:
                    seq_len[-1] += len(line.strip())
        return sorted(seq_len, reverse=True)

    def read_fastq_lens():
        seq_len = []
        with open_text(in_file, "r") as fin:
            for cnt, line in enumerate(fin):
                if cnt % 4 == 1:
                    seq_len.append(len(line.strip()))
        return sorted(seq_len, reverse=True)

    def read_bam_lens():
        try:
            import pysam
        except ImportError as exc:
            raise RuntimeError("Reading BAM statistics requires the optional pysam package") from exc
        seq_len = []
        with pysam.AlignmentFile(in_file, "rb", check_sq=False) as fin:
            for line in fin:
                seq_len.append(line.query_length)
        return sorted(seq_len, reverse=True)

    fname = str(in_file).split(".")
    if fname[-1].lower() == "bam":
        file_type = "bam"
    else:
        file_type = ""
        with open_text(in_file, "r") as fin:
            for line in fin:
                if line[:1] == ">":
                    file_type = "fa"
                elif line[:1] == "@":
                    file_type = "fq"
                break

    if file_type == "fa":
        seq_len = read_fasta_lens()
    elif file_type == "fq":
        seq_len = read_fastq_lens()
    elif file_type == "bam":
        seq_len = read_bam_lens()
    else:
        raise ValueError("Unsupported input file type")

    seq_cnt = len(seq_len)
    if seq_cnt == 0:
        raise ValueError("No sequences were read from the input file")
    min_len = seq_len[-1]
    max_len = seq_len[0]
    total_size = sum(seq_len)
    ave_len = total_size * 1.0 / seq_cnt

    n_threshold = []
    n_values = []
    n_labels = []
    for i in range(90, 40, -10):
        n_threshold.append(i / 100.0 * total_size)
        n_values.append(0)
        n_labels.append("N%d:\t" % i)

    cur_size = 0
    cnt_500 = 0
    cnt_2k = 0
    for i in range(seq_cnt):
        cur_size += seq_len[i]
        for j in range(len(n_values)):
            if n_values[j] == 0 and cur_size >= n_threshold[j]:
                n_values[j] = seq_len[i]
        if seq_len[i] > 500:
            cnt_500 += 1
        if seq_len[i] > 2000:
            cnt_2k += 1

    n_info = ["%s%d\n" % (n_labels[i], n_values[i]) for i in range(len(n_values))]
    info = (
        "number of seq:\t%d\nmin length:\t%d\nmax length:\t%d\ntotal size:\t%d\n"
        "%sAverage length:\t%d\nTotal number (>500bp):\t%d\nTotal number (>2000bp):\t%d"
        % (seq_cnt, min_len, max_len, total_size, "".join(n_info), ave_len, cnt_500, cnt_2k)
    )
    return info


# ---------- Sequence extraction and splitting ----------

def quick_extract_fastx(in_fx, in_li, out_fx):
    read_db = {}
    with open_text(in_li, "r") as fin:
        for line in fin:
            data = line.strip().split()
            if data:
                read_db[data[0]] = ""
    with open_text(in_fx, "r") as fin, open_text(out_fx, "w") as fout:
        is_write = False
        for cnt, line in enumerate(fin):
            if cnt % 2 == 0 and line[:1] in (">", "@"):
                rid = line.strip().split()[0][1:]
                is_write = rid in read_db
            if is_write:
                fout.write(line)


def get_seq_with_bed(in_fa, in_bed, out_fa):
    bed_db = {}
    with open_text(in_bed, "r") as fin:
        for line in fin:
            data = line.strip().split()
            if not data:
                continue
            chrn = data[0]
            sp = int(data[1]) - 1
            ep = int(data[2])
            direct = data[3] if len(data) > 4 else "+"
            gid = data[-1]
            bed_db.setdefault(chrn, []).append([sp, ep, direct, gid])

    fa_db = {}
    with open_text(in_fa, "r") as fin:
        current = None
        for line in fin:
            if line[:1] == ">":
                current = line.strip()[1:]
                fa_db[current] = []
            elif current is not None:
                fa_db[current].append(line.strip())
    for cid in list(fa_db):
        fa_db[cid] = "".join(fa_db[cid])

    with open_text(out_fa, "w") as fout:
        for cid, regions in bed_db.items():
            for sp, ep, direct, gid in regions:
                seq = fa_db[cid][sp:ep]
                if direct != "+":
                    seq = revcomp(seq, upper=True)
                fout.write(">%s\n%s\n" % (gid, seq))


def extract_fasta_with_bed(in_fa, in_bed, out_fa):
    fa_db = {}
    for cid, seq in read_fasta(in_fa, header="first", upper=True):
        fa_db[cid] = seq
    with open_text(in_bed, "r") as fin, open_text(out_fa, "w") as fout:
        for line in fin:
            data = line.strip().split()
            if not data:
                continue
            chrn = data[0]
            sp = int(data[1]) - 1
            ep = int(data[2])
            direct = data[3]
            seq_id = data[4]
            seq = fa_db[chrn][sp:ep]
            if direct == "-":
                seq = revcomp(seq)
            fout.write(">%s\n%s\n" % (seq_id, seq))


def get_seq_from_range(in_fasta, in_bed, out_fasta):
    seq_db = {}
    for rid, seq in read_fasta(in_fasta, header="full"):
        seq_db[rid] = seq
    with open_text(in_bed, "r") as fin, open_text(out_fasta, "w") as fout:
        for line in fin:
            data = line.strip().split()
            if not data:
                continue
            chrn = data[0]
            s = int(data[1])
            e = int(data[2])
            fout.write(">%s[%d:%d]\n%s\n" % (chrn, s, e, seq_db[chrn][s:e + 1]))


def split_fasta_by_chr(in_fasta, out_folder):
    _make_dir(out_folder)
    seq_db = {}
    for rid, seq in read_fasta(in_fasta, header="full"):
        seq_db[rid] = seq
    for rid, seq in seq_db.items():
        if rid[:3].lower() != "chr":
            continue
        with open_text(os.path.join(out_folder, rid + ".fasta"), "w") as fout:
            fout.write(">%s\n%s\n" % (rid, seq))


def split_fasta_by_id(in_fasta, out_folder):
    _make_dir(out_folder)
    seq_db = {}
    for rid, seq in read_fasta(in_fasta, header="first"):
        seq_db[rid] = seq
    for rid, seq in seq_db.items():
        with open_text(os.path.join(out_folder, rid + ".fasta"), "w") as fout:
            fout.write(">%s\n%s\n" % (rid, seq))


def split_fasta_by_count(in_fa, is_seq, cnt, out_dir):
    _make_dir(out_dir)
    seq_db = {}
    rid = None
    seq = ""
    with open_text(in_fa, "r") as fin:
        for line in fin:
            if line[:1] == ">":
                if rid is not None and seq != "":
                    seq_db[rid] = seq
                rid = line.strip()[1:]
                seq = ""
            else:
                seq += line
    if rid is not None:
        seq_db[rid] = seq

    total_seq_cnt = len(seq_db)
    tmp_cnt = int(round(total_seq_cnt * 1.0 / cnt + 0.5))
    if is_seq:
        file_cnt = tmp_cnt
        seq_cnt = cnt
    else:
        file_cnt = cnt
        seq_cnt = tmp_cnt

    base = os.path.basename(in_fa)
    if base.endswith(".fasta"):
        base = base[:-6]
    elif base.endswith(".fa"):
        base = base[:-3]
    id_list = list(seq_db.keys())
    for i in range(file_cnt):
        with open(os.path.join(out_dir, base + "_" + str(i) + ".fa"), "w") as fout:
            for j in range(seq_cnt):
                index = i * seq_cnt + j
                if index < len(id_list):
                    fout.write(">%s\n%s" % (id_list[index], seq_db[id_list[index]]))


# ---------- Masking and format conversion ----------

def _merge_mask_regions(ori_regions):
    new_regions = {}
    for chrn, regions in ori_regions.items():
        merged = []
        for s, e in sorted(regions):
            if not merged or s > merged[-1][1]:
                merged.append([s, e])
            elif e > merged[-1][1]:
                merged[-1][1] = e
        new_regions[chrn] = merged
    return new_regions


def _mask_sequence(seq, regions):
    if not regions:
        return seq
    new_seq = ""
    sp = 0
    for region in regions:
        if region[0] > sp:
            new_seq += seq[sp:region[0]]
        new_seq += "N" * (region[1] - region[0] + 1)
        sp = region[1] + 1
    if sp < len(seq):
        new_seq += seq[sp:]
    return new_seq


def _mask_genome_record(item):
    rid, seq, regions = item
    return ">%s\n%s\n" % (rid, _mask_sequence(seq, regions))


def quick_mask_genome(in_fa, in_bed, out_fa, threshold=150, jobs=1):
    records = read_fasta(in_fa, header="full")
    win_regions = {}
    with open(in_bed, "r") as f_in:
        for line in f_in:
            if not line.strip():
                continue
            data = line.strip().split()
            if len(data) < 4:
                continue
            if int(data[3]) > threshold:
                chrn = data[0]
                sp = int(data[1]) - 1
                ep = int(data[2]) - 1
                win_regions.setdefault(chrn, []).append([sp, ep])
    merged = _merge_mask_regions(win_regions)
    items = [(rid, seq, merged.get(rid, [])) for rid, seq in records]
    results = run_parallel(_mask_genome_record, items, jobs)
    with open_text(out_fa, "w") as fout:
        fout.write("".join(results))


def convert_gbff_to_fasta(in_gbff, out_fa):
    cnt = 0
    err_cnt = 0
    with open_text(in_gbff, "r") as fin, open_text(out_fa, "w") as fout:
        is_write = False
        gn = ""
        gn_len = 0
        seq_len = 0
        for line in fin:
            if not line.strip():
                continue
            data = line.strip().split()
            if data[0] == "LOCUS":
                cnt += 1
                gn = data[1]
                gn_len = int(data[2])
                seq_len = 0
                fout.write(">%s\n" % gn)
                is_write = False
            elif data[0] == "ORIGIN":
                is_write = True
            elif data[0] == "//":
                if gn_len != seq_len:
                    err_cnt += 1
                    emit("\tERROR: %s Comment length: %sbp, current length: %dbp" % (gn, gn_len, seq_len))
                is_write = False
            elif is_write:
                seq = "".join(data[1:])
                seq_len += len(seq)
                fout.write(seq + "\n")
    emit("Total convert %d, error count %d" % (cnt, err_cnt))


def convert_chr_to_ctg(in_fa, in_agp, out_fa):
    fa_db = {}
    for rid, seq in read_fasta(in_fa, header="first", upper=True):
        fa_db[rid] = seq
    ctg_db = {}
    with open_text(in_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] != "W":
                continue
            chrn = data[0]
            sp = int(data[1]) - 1
            ep = int(data[2])
            ctg = data[5]
            direct = data[-1]
            ctg_db[ctg] = [chrn, sp, ep, direct]
    with open_text(out_fa, "w") as fout:
        for ctg in sorted(ctg_db):
            chrn, sp, ep, direct = ctg_db[ctg]
            seq = fa_db[chrn][sp:ep]
            if direct == "-":
                seq = revcomp(seq)
            fout.write(">%s\n%s\n" % (ctg, seq))


def split_ctg_with_agp(in_fa, in_agp, out_dir):
    _make_dir(out_dir)
    fa_db = {}
    for rid, seq in read_fasta(in_fa, header="first"):
        fa_db[rid] = seq
    chr_ctgs = {}
    with open_text(in_agp, "r") as fin:
        for line in fin:
            if not line.strip() or line[:1] == "#":
                continue
            data = line.strip().split()
            if data[4] != "W":
                continue
            chrn = data[0]
            ctg = data[5]
            if chrn == ctg:
                chrn = "Unanchored"
            chr_ctgs.setdefault(chrn, []).append(ctg)
    for chrn, ctgs in chr_ctgs.items():
        with open_text(os.path.join(out_dir, "%s.fasta" % chrn), "w") as fout:
            for cid in ctgs:
                fout.write(">%s\n%s\n" % (cid, fa_db[cid]))


# ---------- CLI handlers ----------

def _cmd_gap_cnt(args):
    records = read_fasta(args.input, header="full")
    lines = calc_gap_cnt_records(records, args.jobs)
    text = "\n".join(lines)
    if args.output:
        with open(args.output, "w") as fout:
            fout.write(text + "\n")
    else:
        emit(text)


def _cmd_chr_len(args):
    rows = get_chr_len_info(args.input, args.chr_only)
    with open(args.output, "w") as fout:
        for row in rows:
            fout.write(row + "\n")


def _search_gaps(seq):
    gaps_db = []
    start = None
    for i, ch in enumerate(seq):
        if ch.lower() == "n":
            if start is None:
                start = i
        elif start is not None:
            gaps_db.append([start, i - 1])
            start = None
    if start is not None:
        gaps_db.append([start, len(seq) - 1])
    cnt_n = sum(region[1] - region[0] + 1 for region in gaps_db)
    return gaps_db, cnt_n


def _eval_filled_gap_record(item):
    rid, ref_seq, query_seq = item
    ref_gaps_db, ref_gaps_cnt = _search_gaps(ref_seq)
    query_gaps_cnt = sum(1 for ch in query_seq if ch.lower() == "n")
    lines = [rid]
    if ref_gaps_cnt != 0:
        lines.append("Filled %0.2f%%" % ((ref_gaps_cnt - query_gaps_cnt) * 1.0 / ref_gaps_cnt * 100.0))
    else:
        lines.append("No gaps")
    for region in ref_gaps_db:
        s, e = region
        lines.append("Region %d-%d:" % (s, e))
        lines.append(query_seq[s:e + 1])
    lines.append("")
    return "\n".join(lines) + "\n"


def _cmd_eval_filled_gaps(args):
    ref_seq_db = {}
    for rid, seq in read_fasta(args.ref, header="full"):
        ref_seq_db[rid] = seq
    query_seq_db = {}
    for rid, seq in read_fasta(args.query, header="full"):
        query_seq_db[rid] = seq
    items = [(rid, ref_seq_db[rid], query_seq_db[rid]) for rid in ref_seq_db]
    results = run_parallel(_eval_filled_gap_record, items, args.jobs)
    with open(args.output, "w") as fout:
        fout.write("".join(results))


def _cmd_filter_cds(args):
    filter_cds_records(args.input, args.output, args.jobs)


def _cmd_check_cds(args):
    text = check_cds_summary(args.input, args.detail, args.jobs)
    if args.output:
        with open(args.output, "w") as fout:
            fout.write(text + "\n")
    else:
        emit(text)


def _cmd_seq_stat(args):
    info = seq_stat_info(args.input)
    if args.output:
        with open(args.output, "w") as fout:
            fout.write(info + "\n")
    else:
        emit(info)


def _cmd_extract_fastx(args):
    quick_extract_fastx(args.input, args.list, args.output)


def _cmd_extract_seq_bed(args):
    get_seq_with_bed(args.input, args.bed, args.output)


def _cmd_extract_seq_bed5(args):
    extract_fasta_with_bed(args.input, args.bed, args.output)


def _cmd_subseq(args):
    get_seq_from_range(args.input, args.bed, args.output)


def _cmd_split_chr(args):
    split_fasta_by_chr(args.input, args.out_dir)


def _cmd_split_id(args):
    split_fasta_by_id(args.input, args.out_dir)


def _cmd_split_count(args):
    split_fasta_by_count(args.input, args.mode.upper() == "S", args.count, args.out_dir)


def _cmd_mask_genome(args):
    quick_mask_genome(args.input, args.bed, args.output, args.threshold, args.jobs)


def _cmd_gbff_to_fasta(args):
    convert_gbff_to_fasta(args.input, args.output)


def _cmd_chr_to_ctg(args):
    convert_chr_to_ctg(args.input, args.agp, args.output)


def _cmd_split_ctg_agp(args):
    split_ctg_with_agp(args.input, args.agp, args.out_dir)


# ---------- CLI registration ----------

def register(subparsers):
    group = subparsers.add_parser("fasta", help="FASTA/FASTQ/GenBank sequence file tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="fasta subcommands")
    cmds.required = True

    p = cmds.add_parser("chr-len", help="Report sequence lengths in a FASTA file")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file (supports .gz)")
    p.add_argument("-o", "--output", required=True, help="Output length table file")
    p.add_argument("--chr-only", action="store_true", help="Only keep sequence IDs starting with chr")
    p.set_defaults(func=_cmd_chr_len)

    p = cmds.add_parser("gap-cnt", help="Count contiguous N gaps in each sequence")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-o", "--output", help="Output file (default: stdout)")
    add_jobs_argument(p)
    p.set_defaults(func=_cmd_gap_cnt)

    p = cmds.add_parser("eval-filled-gaps", help="Evaluate gap filling of a reference assembly in a query assembly")
    p.add_argument("-r", "--ref", required=True, help="Reference FASTA file")
    p.add_argument("-q", "--query", required=True, help="Query FASTA file")
    p.add_argument("-o", "--output", required=True, help="Output report file")
    add_jobs_argument(p)
    p.set_defaults(func=_cmd_eval_filled_gaps)

    p = cmds.add_parser("filter-cds", help="Extract invalid CDS records failing completeness checks")
    p.add_argument("-i", "--input", required=True, help="Input CDS FASTA file")
    p.add_argument("-o", "--output", required=True, help="Output file of invalid CDS records")
    add_jobs_argument(p)
    p.set_defaults(func=_cmd_filter_cds)

    p = cmds.add_parser("check-cds", help="Validate CDS records and summarize error categories")
    p.add_argument("-i", "--input", required=True, help="Input CDS FASTA file")
    p.add_argument("--detail", action="store_true", help="Show details for each invalid CDS")
    p.add_argument("-o", "--output", help="Output file (default: stdout)")
    add_jobs_argument(p)
    p.set_defaults(func=_cmd_check_cds)

    p = cmds.add_parser("seq-stat", help="Summarize sequence count, lengths, N50 and related metrics")
    p.add_argument("-i", "--input", required=True, help="Input FASTA/FASTQ file (supports .gz; BAM requires pysam)")
    p.add_argument("-o", "--output", help="Output file (default: stdout)")
    p.set_defaults(func=_cmd_seq_stat)

    p = cmds.add_parser("extract-fastx", help="Extract FASTA/FASTQ records by an ID list")
    p.add_argument("-i", "--input", required=True, help="Input FASTA/FASTQ file (supports .gz)")
    p.add_argument("-l", "--list", required=True, help="File containing sequence IDs")
    p.add_argument("-o", "--output", required=True, help="Output FASTA/FASTQ file (supports .gz)")
    p.set_defaults(func=_cmd_extract_fastx)

    p = cmds.add_parser("extract-seq-bed", help="Extract sequences using a 4/5-column BED file (1-based coordinates)")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file (supports .gz)")
    p.add_argument("-b", "--bed", required=True, help="BED file: chr start end id or chr start end strand id")
    p.add_argument("-o", "--output", required=True, help="Output FASTA file")
    p.set_defaults(func=_cmd_extract_seq_bed)

    p = cmds.add_parser("extract-seq-bed5", help="Extract sequences using a 5-column BED file (1-based coordinates)")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-b", "--bed", required=True, help="5-column BED file: chr start end strand id")
    p.add_argument("-o", "--output", required=True, help="Output FASTA file")
    p.set_defaults(func=_cmd_extract_seq_bed5)

    p = cmds.add_parser("subseq", help="Extract subsequences directly from BED coordinates (0-based, inclusive)")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-b", "--bed", required=True, help="BED file: chr start end")
    p.add_argument("-o", "--output", required=True, help="Output FASTA file")
    p.set_defaults(func=_cmd_subseq)

    p = cmds.add_parser("split-chr", help="Split a FASTA file into one file per chromosome")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-d", "--out-dir", required=True, help="Output directory")
    p.set_defaults(func=_cmd_split_chr)

    p = cmds.add_parser("split-id", help="Split a FASTA file into one file per sequence ID")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-d", "--out-dir", required=True, help="Output directory")
    p.set_defaults(func=_cmd_split_id)

    p = cmds.add_parser("split-count", help="Split a FASTA file by the number of sequences or files")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-m", "--mode", required=True, choices=["S", "F", "s", "f"], help="S: thick sequences per file; F: number of output files")
    p.add_argument("-n", "--count", required=True, type=int, help="Sequence count or file count")
    p.add_argument("-d", "--out-dir", required=True, help="Output directory")
    p.set_defaults(func=_cmd_split_count)

    p = cmds.add_parser("mask-genome", help="Mask genome intervals from a BED file as N (score threshold in column 4)")
    p.add_argument("-i", "--input", required=True, help="Input FASTA file")
    p.add_argument("-b", "--bed", required=True, help="BED file (column 4 is score/length; mask only if greater than threshold)")
    p.add_argument("-o", "--output", required=True, help="Output FASTA file")
    p.add_argument("-t", "--threshold", type=int, default=150, help="Column 4 threshold, default 150")
    add_jobs_argument(p)
    p.set_defaults(func=_cmd_mask_genome)

    p = cmds.add_parser("gbff-to-fasta", help="Convert an NCBI GBFF file to FASTA")
    p.add_argument("-i", "--input", required=True, help="Input GBFF file")
    p.add_argument("-o", "--output", required=True, help="Output FASTA file")
    p.set_defaults(func=_cmd_gbff_to_fasta)

    p = cmds.add_parser("chr-to-ctg", help="Restore contig FASTA sequences from a chromosome assembly using AGP")
    p.add_argument("-i", "--input", required=True, help="Input chromosome-level FASTA file")
    p.add_argument("-a", "--agp", required=True, help="AGP file")
    p.add_argument("-o", "--output", required=True, help="Output contig FASTA file")
    p.set_defaults(func=_cmd_chr_to_ctg)

    p = cmds.add_parser("split-ctg-agp", help="Group and split contig FASTA sequences by chromosome using AGP")
    p.add_argument("-i", "--input", required=True, help="Input contig FASTA file")
    p.add_argument("-a", "--agp", required=True, help="AGP file")
    p.add_argument("-d", "--out-dir", required=True, help="Output directory")
    p.set_defaults(func=_cmd_split_ctg_agp)
