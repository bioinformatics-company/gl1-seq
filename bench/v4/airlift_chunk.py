"""One chunk of the AirLift arm's FastRemap step (bench/v4/arms.py arm_airlift, 5.11.7).

    python3 -I bench/v4/airlift_chunk.py JOB.json          lift the chunk (FastRemap)
    python3 -I bench/v4/airlift_chunk.py emit JOB.json     its records as SAM under the new header

AirLift's run_pipeline.sh runs FastRemap once over the whole old BAM. The arm runs it in chunks of the
old reference, as many at a time as there are threads (the same chunks as the CrossMap arm): each
chunk's records are written to a BAM of their own (FastRemap reads a file whose name ends in .bam),
lifted by FastRemap through the exact chain with the library's insert size, and the chunk's input
removed. FastRemap writes PREFIX.bam and its list of the reads it did not lift.

FastRemap keeps the old BAM's header (its sequence list and lengths). `emit` writes the arm's header
(the new reference's sequences, in its order, and the old BAM's read groups) and then the lifted
records as SAM text, so that samtools reads each record's sequence by its name: the records take the
new reference's header whatever the order of the two sequence lists.

JOB.json: samtools, fastremap (argument lists), old_bam, regions (samtools view regions), start
(1-based: records whose POS is at least this, for a range of a long sequence), chain, prefix,
unmapped, insert {mean, sd, fold}, header (the arm's SAM header)."""
import json
import os
import subprocess
import sys


def run(argv, **kw):
    p = subprocess.run([str(a) for a in argv], stderr=subprocess.PIPE, **kw)
    if p.returncode != 0:
        sys.stderr.write("%s exited %d: %s\n" % (argv[0], p.returncode, p.stderr.decode(errors="replace")[-3000:]))
        sys.exit(p.returncode or 1)
    return p


def emit(J: dict) -> None:
    """The arm's header, then the lifted records as SAM text (no header of their own), on stdout."""
    out = sys.stdout.buffer
    with open(J["header"], "rb") as f:
        out.write(f.read())
    out.flush()
    p = subprocess.run([str(a) for a in J["samtools"]] + ["view", os.path.abspath(J["prefix"]) + ".fr.bam"],
                       stdout=out.fileno(), stderr=subprocess.PIPE)
    if p.returncode != 0:
        sys.stderr.write("samtools view exited %d: %s\n" % (p.returncode, p.stderr.decode(errors="replace")[-3000:]))
        sys.exit(p.returncode or 1)


def main() -> None:
    if sys.argv[1] == "emit":
        with open(sys.argv[2]) as f:
            emit(json.load(f))
        return
    with open(sys.argv[1]) as f:
        J = json.load(f)
    st, fr = list(J["samtools"]), list(J["fastremap"])
    prefix = os.path.abspath(J["prefix"])
    chunk = prefix + ".in.bam"
    expr = ["-e", "pos>=%d" % J["start"]] if int(J.get("start") or 1) > 1 else []
    run(st + ["view", "-1", "-o", chunk] + expr + [J["old_bam"]] + list(J["regions"]))
    isz = J["insert"]
    with open(prefix + ".fastremap.log", "wb") as log:
        run(fr + ["-f", "bam", "-c", J["chain"], "-i", chunk, "-u", J["unmapped"], "-o", prefix + ".fr",
                  "-m", int(round(isz["mean"])), "-s", max(1, int(round(isz["sd"]))), "-t", int(round(isz["fold"]))],
            stdout=log, cwd=os.path.dirname(prefix))
    os.remove(chunk)
    out = prefix + ".fr.bam"
    if not os.path.exists(out) or not os.path.exists(J["unmapped"]):
        sys.stderr.write("FastRemap wrote no %s or no %s\n" % (out, J["unmapped"]))
        sys.exit(2)


if __name__ == "__main__":
    main()
