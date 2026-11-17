"""Stand-ins for AirLift's programs in the cloud test of the campaign (bench/v4/standin.py), where
bwa, FastRemap and seqtk are not installed. They do what the AirLift arm needs of each, in the
programs' own command lines and file formats, so that the arm's every step runs; they are not the
programs, and nothing they produce is a measurement of AirLift (the campaign machine runs bwa
0.7.18, fastremap-bio 1.0.0 and seqtk 1.4 from AirLift's environment).

  bwa index -p PREFIX FASTA              notes the FASTA (PREFIX.ann)
  bwa aln [opts] PREFIX QUERY.fa         a stand-in .sai naming the query file
  bwa samse PREFIX SAI QUERY.fa          SAM: each query at its first exact copy (either strand)
  FastRemap -f bam -c CHAIN -i IN.bam -u UNMAPPED -o PREFIX [-m M -s S -t F]
                                         each record through the chain's blocks (none: listed as
                                         not lifted; several: lifted to the first, flagged
                                         secondary), the proper-pair flag set from the insert size
  seqtk subseq IN.fq[.gz] NAMES          the records whose name is listed

    python3 -I bench/v4/standin_airlift.py [--sys-path DIR] PROGRAM ARGS...
"""
import bisect
import gzip
import json
import os
import sys


def bwa(args):
    cmd = args[0]
    if cmd == "index":
        prefix, fa = args[args.index("-p") + 1], args[-1]
        for x in (".amb", ".bwt", ".pac", ".sa"):
            open(prefix + x, "w").close()
        with open(prefix + ".ann", "w") as f:
            json.dump({"fasta": os.path.abspath(fa)}, f)
        return
    if cmd == "aln":
        prefix, query = args[-2], args[-1]
        sys.stdout.write(json.dumps({"query": os.path.abspath(query), "prefix": prefix}) + "\n")
        return
    if cmd == "samse":
        prefix, query = args[1], args[3]
        with open(prefix + ".ann") as f:
            fa = json.load(f)["fasta"]
        seqs = read_fasta(fa)
        out = sys.stdout
        for n, s in seqs:
            out.write("@SQ\tSN:%s\tLN:%d\n" % (n, len(s)))
        comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        for qn, q in read_fasta(query):
            Q = q.upper()
            hit = None
            for strand, probe in ((0, Q), (16, Q.translate(comp)[::-1])):
                for n, s in seqs:
                    k = s.find(probe)
                    if k >= 0:
                        hit = (strand, n, k)
                        break
                if hit:
                    break
            if hit:
                out.write("%s\t%d\t%s\t%d\t37\t%dM\t*\t0\t0\t%s\t*\n" % (qn, hit[0], hit[1], hit[2] + 1, len(Q), Q))
            else:
                out.write("%s\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t*\n" % (qn, Q))
        return
    raise SystemExit("bwa stand-in: %s is not emulated" % cmd)


def read_fasta(path):
    out, name, buf = [], None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf).upper()))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf).upper()))
    return out


def read_chain(path):
    blocks, qsize = {}, {}
    t = q = None
    with open(path) as f:
        for line in f:
            w = line.split()
            if not w:
                continue
            if w[0] == "chain":
                tname, tstart, qname, qs, qstart = w[2], int(w[5]), w[7], int(w[8]), int(w[10])
                qsize[qname] = qs
                t, q = tstart, qstart
                continue
            size = int(w[0])
            blocks.setdefault(tname, []).append((t, t + size, q, qname))
            if len(w) == 3:
                t += size + int(w[1])
                q += size + int(w[2])
    for v in blocks.values():
        v.sort()
    return blocks, qsize


def fastremap(args):
    import pysam
    opt = {args[i]: args[i + 1] for i in range(0, len(args) - 1, 2)}
    blocks, qsize = read_chain(opt["-c"])
    starts = {k: [b[0] for b in v] for k, v in blocks.items()}
    mean, sd, fold = float(opt.get("-m", 200)), float(opt.get("-s", 30)), float(opt.get("-t", 3))

    def lift(chrom, s, e):
        v = blocks.get(chrom)
        if not v:
            return []
        k = max(0, bisect.bisect_right(starts[chrom], s) - 1)
        out = []
        while k < len(v) and v[k][0] < e:
            t0, t1, q0, qn = v[k]
            if t1 > s:
                a = max(s, t0)
                out.append((qn, q0 + a - t0))
            k += 1
        return out

    src = pysam.AlignmentFile(opt["-i"], "rb")
    hd = src.header.to_dict()
    for sq in hd.get("SQ", []):
        sq["LN"] = qsize.get(sq["SN"], sq["LN"])
    hd.setdefault("PG", []).append({"ID": "FastRemap", "PN": "FastRemap (stand-in)", "VN": "1.0"})
    out = pysam.AlignmentFile(os.path.join(os.getcwd(), opt["-o"] + ".bam"), "wb", header=hd)
    um = open(opt["-u"], "w")
    for r in src:
        nm = r.query_name + (".1" if r.is_read1 else ".2" if r.is_read2 else "")
        if r.is_unmapped:
            um.write("chr\t%d\t%d\t%s\n" % (max(0, r.reference_start), max(0, r.reference_start), nm))
            continue
        segs = lift(r.reference_name, r.reference_start, r.reference_end)
        if not segs:
            um.write("%s\t%d\t%d\t%s\n" % (r.reference_name, r.reference_start, r.reference_end, nm))
            continue
        a = pysam.AlignedSegment(out.header)
        a.query_name, a.flag = r.query_name, r.flag
        a.reference_name, a.reference_start = segs[0][0], segs[0][1]
        a.mapping_quality, a.cigarstring = r.mapping_quality, r.cigarstring
        a.query_sequence, a.query_qualities = r.query_sequence, r.query_qualities
        a.set_tags(r.get_tags())
        if len(segs) > 1:
            a.flag |= 0x100
        if r.is_paired and not r.mate_is_unmapped:
            m = lift(r.next_reference_name, r.next_reference_start, r.next_reference_start + 1)
            if m:
                a.next_reference_name, a.next_reference_start = m[0][0], m[0][1]
                a.template_length = r.template_length
            else:
                a.flag |= 0x8
                a.next_reference_id, a.next_reference_start, a.template_length = -1, -1, 0
        else:
            a.next_reference_id, a.next_reference_start, a.template_length = -1, -1, 0
        proper = (a.is_paired and not a.mate_is_unmapped and a.next_reference_id == a.reference_id
                  and a.is_reverse != a.mate_is_reverse and abs(abs(a.template_length) - mean) <= fold * sd)
        a.flag = (a.flag | 0x2) if proper else (a.flag & ~0x2)
        out.write(a)
    out.close()
    um.close()


def seqtk(args):
    if args[0] != "subseq":
        raise SystemExit("seqtk stand-in: %s is not emulated" % args[0])
    with open(args[2]) as f:
        want = set(f.read().split())
    op = gzip.open if args[1].endswith(".gz") else open
    out = sys.stdout
    with op(args[1], "rt") as f:
        while True:
            rec = [f.readline() for _ in range(4)]
            if not rec[0]:
                break
            if rec[0][1:].split(None, 1)[0] in want:
                out.write("".join(rec))


def main():
    a = sys.argv[1:]
    if a and a[0] == "--sys-path":
        sys.path.insert(0, a[1])
        a = a[2:]
    prog, rest = a[0], a[1:]
    {"bwa": bwa, "FastRemap": fastremap, "fastremap": fastremap, "seqtk": seqtk}[prog](rest)


if __name__ == "__main__":
    main()
