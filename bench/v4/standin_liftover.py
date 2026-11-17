"""A stand-in for `bcftools +liftover` (BCFtools/liftover) where the plugin is not built: the same
command line as the campaign's bcftools_liftover arm uses, and the simplest behaviour that exercises
that arm and its evaluation on the stand-in campaign (bench/v4/standin.py). It is not the tool and no
result of it is a result about the tool.

    python3 -I standin_liftover.py +liftover --no-version -Ov -o OUT.vcf IN.vcf -- \
        -s OLD.fa -f NEW.fa -c CHAIN --reject REJECTED.vcf --reject-type v

A record is lifted when its REF allele lies inside one block of the chain and the new reference has
the same letters there; every other record goes to the rejected file. Both FASTA files need their
.fai index beside them. Standard library only."""
import bisect
import sys


def fai_of(fa):
    out = {}
    with open(fa + ".fai") as f:
        for line in f:
            t = line.split("\t")
            out[t[0]] = (int(t[1]), int(t[2]), int(t[3]), int(t[4]))
    return out


def fetch(g, e, pos, n):
    length, off, lb, lw = e
    if pos < 0 or pos + n > length:
        return ""
    g.seek(off + pos // lb * lw + pos % lb)
    return g.read(n + (n + pos % lb) // lb * (lw - lb) + 2).replace(b"\n", b"").replace(b"\r", b"")[:n].decode("ascii", "replace").upper()


def blocks_of(chain):
    """{old name: sorted [(old start, old end, new name, new start)]} of a UCSC chain file."""
    by = {}
    t = q = None
    with open(chain) as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                t_name, t, q_name, q = p[2], int(p[5]), p[7], int(p[10])
                continue
            size = int(p[0])
            by.setdefault(t_name, []).append((t, t + size, q_name, q))
            t += size + (int(p[1]) if len(p) > 1 else 0)
            q += size + (int(p[2]) if len(p) > 2 else 0)
    return {k: sorted(v) for k, v in by.items()}


def main():
    a = sys.argv[1:]
    if "--version" in a:
        print("bcftools +liftover stand-in (bench/v4/standin_liftover.py; not BCFtools/liftover)")
        return
    if not a or a[0] != "+liftover" or "--" not in a:
        raise SystemExit("usage: standin_liftover.py +liftover [-o OUT] IN.vcf -- -s OLD.fa -f NEW.fa -c CHAIN [--reject FILE]")
    gen, plug = a[1:a.index("--")], a[a.index("--") + 1:]
    opt = lambda v, k, d=None: v[v.index(k) + 1] if k in v else d  # noqa: E731
    out, new_fa, chain, rej = opt(gen, "-o"), opt(plug, "-f"), opt(plug, "-c"), opt(plug, "--reject")
    skip = {i + 1 for i, x in enumerate(gen) if x == "-o"}
    src = [x for i, x in enumerate(gen) if not x.startswith("-") and i not in skip][-1]
    blocks, fai = blocks_of(chain), fai_of(new_fa)
    starts = {k: [b[0] for b in v] for k, v in blocks.items()}
    lifted = rejected = 0
    with open(src) as f, open(out, "w") as w, open(new_fa, "rb") as g, open(rej or "/dev/null", "w") as r:
        for line in f:
            if line.startswith("##contig="):
                continue
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    for nm, e in fai.items():
                        w.write("##contig=<ID=%s,length=%d>\n" % (nm, e[0]))
                        r.write("##contig=<ID=%s,length=%d>\n" % (nm, e[0]))
                w.write(line)
                r.write(line)
                continue
            t = line.split("\t", 5)
            pos, ref = int(t[1]) - 1, t[3].upper()
            v = blocks.get(t[0], [])
            k = bisect.bisect_right(starts.get(t[0], []), pos) - 1
            ok = False
            if k >= 0 and pos + len(ref) <= v[k][1]:
                q_name, q = v[k][2], v[k][3] + pos - v[k][0]
                if q_name in fai and fetch(g, fai[q_name], q, len(ref)) == ref:
                    w.write("\t".join([q_name, str(q + 1)] + t[2:]))
                    ok = True
            if ok:
                lifted += 1
            else:
                rejected += 1
                r.write(line)
    print("stand-in liftover: %d lifted, %d rejected" % (lifted, rejected), file=sys.stderr)


if __name__ == "__main__":
    main()
