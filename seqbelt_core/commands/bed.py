"""BED interval file utilities."""
from ..io import open_text


def read_bed(in_bed):
    bed_db = {}
    with open_text(in_bed, "r") as f_in:
        for line in f_in:
            if not line.strip():
                continue
            data = line.strip().split()
            chrn = data[0]
            sp = int(data[1])
            ep = int(data[2])
            gn = data[-1] if len(data) > 3 else ""
            if sp > ep:
                sp, ep = ep, sp
            bed_db.setdefault(chrn, []).append([sp, ep, gn])
    return bed_db


def merge_bed_regions(in_bed, out_bed, max_distance):
    region_db = read_bed(in_bed)
    new_regions = {}
    for chrn in region_db:
        new_regions[chrn] = []
        tmp_list = []
        tmp_gns = [[]]
        laste = 0
        for region in sorted(region_db[chrn]):
            s, e, gn = region
            if not tmp_list:
                tmp_list.append(s)
                laste = e
            else:
                if s > laste + max_distance:
                    tmp_list.append(laste)
                    tmp_list.append(s)
                    tmp_gns.append([])
                    laste = e
                elif e > laste:
                    laste = e
            tmp_gns[-1].extend(gn)
        if tmp_list:
            tmp_list.append(laste)
        for i in range(0, len(tmp_list), 2):
            s = tmp_list[i]
            e = tmp_list[i + 1]
            gns = "".join(tmp_gns[i // 2])
            gns = list(set(gns.split(",")))
            new_gns = [gn for gn in gns if gn != ""]
            new_regions[chrn].append([s, e, ",".join(new_gns)])
    with open_text(out_bed, "w") as f_out:
        for chrn in sorted(new_regions):
            for region in new_regions[chrn]:
                f_out.write("%s\t%d\t%d\t%s\n" % (chrn, region[0], region[1], region[2]))


def register(subparsers):
    group = subparsers.add_parser("bed", help="BED interval file tools")
    cmds = group.add_subparsers(dest="command", metavar="<command>", title="bed subcommands")
    cmds.required = True

    p = cmds.add_parser("merge", help="Merge overlapping or nearby BED intervals and deduplicate gene names")
    p.add_argument("-i", "--input", required=True, help="Input BED file (column 4 contains gene names)")
    p.add_argument("-o", "--output", required=True, help="Output BED file")
    p.add_argument("-d", "--max-distance", required=True, type=int, help="Maximum distance allowed for merging")
    p.set_defaults(func=lambda a: merge_bed_regions(a.input, a.output, a.max_distance))
