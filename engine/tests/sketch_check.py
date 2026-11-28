"""Check that the engine's candidate minimizers contain every minimizer minimap2's own mm_sketch
emits (C harness linked against minimap2 2.28's sketch.c), on random sequences with ambiguous bases,
lower case, tandem and interspersed repeats, very short sequences, and real reads.

    python3 engine/tests/sketch_check.py ENGINE_BINARY SKETCH_HARNESS [READS.fq ...]
"""
import random
import subprocess
import sys

eng, harness = sys.argv[1], sys.argv[2]
rng = random.Random(2024)
seqs = []
for i in range(60000):
    L = rng.choice([0, 1, 5, 10, 20, 21, 25, 31, 32, 40, 75, 100, 150, 151, 250, rng.randrange(300)])
    kind = i % 6
    if kind == 0:
        s = "".join(rng.choice("ACGTN") for _ in range(L))
    elif kind == 1:
        s = "".join(rng.choice("ACGTacgtn") for _ in range(L))
    elif kind == 2:
        unit = "".join(rng.choice("ACGT") for _ in range(rng.randrange(1, 12)))
        s = (unit * (L // max(1, len(unit)) + 1))[:L]
    elif kind == 3:
        s = "".join(rng.choice("AC") for _ in range(L))
    elif kind == 4:
        base = "".join(rng.choice("ACGT") for _ in range(30))
        s = "".join(base if rng.random() < 0.5 else rng.choice("ACGTN") for _ in range(max(1, L // 30)))[:L]
    else:
        s = "".join(rng.choice("ACGT") for _ in range(L))
        if L > 20:
            for _ in range(rng.randrange(3)):
                j = rng.randrange(L)
                s = s[:j] + "N" * rng.randrange(1, 15) + s[j:]
    seqs.append(s)
for path in sys.argv[3:]:
    with open(path) as f:
        for k, line in enumerate(f):
            if k % 4 == 1:
                seqs.append(line.strip())
            if k > 4 * 200000:
                break
data = ("\n".join(seqs) + "\n").encode()
bad = 0
tested = 0
for (w, k) in [(11, 21), (10, 15), (5, 19), (3, 5), (1, 11), (25, 27)]:
    a = subprocess.run([harness, str(w), str(k)], input=data, capture_output=True, check=True).stdout.split(b"\n")
    b = subprocess.run([eng, "debug-candidates", "--w", str(w), "--k", str(k)], input=data, capture_output=True,
                       check=True).stdout.split(b"\n")
    assert len(a) == len(b), (len(a), len(b))
    extra = total = 0
    for i, (x, y) in enumerate(zip(a, b)):
        mm = set(x.split())
        cand = set(y.split())
        tested += 1
        total += len(mm)
        extra += len(cand - mm)
        if not mm <= cand:
            bad += 1
            if bad < 5:
                print("NOT A SUPERSET w=%d k=%d seq=%r missing=%s" % (w, k, seqs[i] if i < len(seqs) else "", mm - cand))
    print("w=%d k=%d: %d sequences, %d minimizers, %d extra candidates (%.1f%%)" % (w, k, len(a) - 1, total, extra,
                                                                                 100.0 * extra / max(1, total)))
print("sketch checks: %d, failures: %d" % (tested, bad))
sys.exit(1 if bad else 0)
