#!/usr/bin/env python3
"""The whole-genome release's helpers (genome/whole_genome.sh runs them; 5.11.19).

    python3 -I genome/whole_genome.py pilot   --rpc URL --registry 0x.. --out pilot.json [--assembly "GRCh38 chr21 (pilot)"]
    python3 -I genome/whole_genome.py inputs  --work WK --ped PED --vcf-dir DIR --samples "A B C" --sums SHA256SUMS
                                              --panel-url URL --ref-url URL --gtf-url URL [--pilot pilot.json]
                                              [--uniprot-headers FILE] [--exclude chrEBV]
    python3 -I genome/whole_genome.py compare --pack OUT/genome.gsqpack --pilot pilot.json [--sequence chr21]
    python3 -I genome/whole_genome.py cost    --out OUT [--gwei 50] [--rpc URL --from 0x..]
    python3 -I genome/whole_genome.py entries --rpc URL --registry 0x.. --pack OUT/genome.gsqpack
    python3 -I genome/whole_genome.py sexcheck --out OUT --genomes genomes.json

`pilot` reads the pilot's entries from the registry (its assembly, its sequences and layers, every
genome's manifest), checking every object against its id. `inputs` writes genomes.json (the genomes,
their VCF files, which sequences each carries once, the pseudoautosomal regions), assembly-meta.json
and genes-meta.json from the IGSR pedigree file, the files' SHA-256 and, with --pilot, the entries the
new ones supersede. `compare` checks that the prepared pack holds the pilot's sequence exactly as the
chain does: the same reference sequence and layers, and for every genome the same deltas and haplotype
ids, so that its objects are reused, not written again. `cost` gives the plan by entry: objects,
bytes, gas and L1, and the account's balance. `entries` checks that the registry holds every entry
of the pack, active and as the pack has it (a quick check; deploy.py verify reads every object).
`sexcheck` checks each genome carried once on chrX (a man, by the pedigree file) against its own
genotypes: outside the pseudoautosomal regions a man's are homozygous or haploid, and a share of
heterozygous ones as a woman's has means the sample or the file is not what it says (exit 2).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from gl1seq.genome.pack import Pack                      # noqa: E402
from gl1seq.genome.reader import Genomes                 # noqa: E402

PILOT_ASSEMBLY = "GRCh38 chr21 (pilot)"
# GRCh38's pseudoautosomal regions of chrX, 0-based and half-open: PAR1 X:10,001-2,781,479 and PAR2
# X:155,701,383-156,030,895 (Ensembl, GRCh38). A male's genotypes there have the Y's copy as their second.
GRCH38_PAR = {"chrX": [[10000, 2781479], [155701382, 156030895]]}
LAYER_NAMES = {1: "overview", 2: "soft mask", 3: "genes"}


def die(text: str) -> None:
    raise SystemExit(text)


# ----------------------------------------------------------------------------- pilot
def cmd_pilot(a) -> int:
    from gl1seq.genome.chain_source import Chain, ChainPack
    Chain.BATCH = 1                     # one call a request, as the public endpoint's light tier takes them
    chain = Chain(a.rpc, a.registry)
    pick = [x for x in chain.assemblies() if x["name"] == a.assembly]
    if not pick:
        die("the registry %s holds no assembly named %r" % (a.registry, a.assembly))
    cp = ChainPack(chain, assembly=a.assembly)
    gs = Genomes(cp, assembly=a.assembly)
    asm = gs.assembly
    out = {"chain_id": chain.chain_id, "block": chain.block, "registry": chain.registry, "store": chain.store,
           "assembly": {"id": asm["id"], "name": asm["name"], "status": asm["status"], "meta": asm["meta"],
                        "sequences": {nm: {"id": "0x" + sid.hex(), "n": n} for nm, (sid, n, _m) in gs.members.items()},
                        "layers": {"%s/%d" % k: {"count": v[0], "top": "0x" + v[1].hex()} for k, v in gs._layers().items()}},
           "genomes": []}
    for name, g in gs.genomes.items():
        recs = gs.manifest(name)
        out["genomes"].append({"name": name, "id": g["id"], "status": g["status"], "meta": g["meta"],
                               "records": [dict(r, delta_top="0x" + r["delta_top"].hex(), result_id="0x" + r["result_id"].hex())
                                           for r in recs]})
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
    print("the pilot: assembly %s (%s), %d sequence(s): %s; %d genomes: %s" % (
        asm["name"], asm["id"], len(gs.members), ", ".join(gs.members), len(out["genomes"]),
        " ".join(g["name"] for g in out["genomes"])))
    return 0


# ----------------------------------------------------------------------------- inputs
def read_ped(path: str) -> dict:
    """The IGSR pedigree file's rows by sample: its columns found by name (any case; Sex also as Gender)."""
    with open(path) as f:
        rows = [l.split() for l in f if l.strip()]
    head = rows[0]
    low = {h.lower(): i for i, h in enumerate(head)}
    need = ["FamilyID", "SampleID", "FatherID", "MotherID", "Sex", "Population", "Superpopulation"]
    col = {}
    for h in need:
        for name in (h.lower(),) + (("gender",) if h == "Sex" else ()):
            if name in low:
                col[h] = low[name]
                break
    missing = [h for h in need if h not in col]
    if missing:
        die("the pedigree file's header is %r: it lacks %s" % (head, ", ".join(missing)))
    short = [r for r in rows[1:] if len(r) <= max(col.values())]
    if short:
        die("the pedigree file has rows with fewer columns than its header (the first: %r)" % (short[0],))
    return {r[col["SampleID"]]: {h: r[col[h]] for h in need} for r in rows[1:]}


def read_sums(path: str) -> dict:
    out = {}
    if path and os.path.exists(path):
        for line in open(path):
            p = line.split()
            if len(p) == 2:
                out[p[1].lstrip("*")] = p[0]
    return out


def cmd_inputs(a) -> int:
    ped = read_ped(a.ped)
    sums = read_sums(a.sums)
    samples = a.samples.split()
    missing = [s for s in samples if s not in ped]
    if missing:
        die("not in the IGSR pedigree file: %s" % ", ".join(missing))
    pilot = json.load(open(a.pilot)) if a.pilot else None
    pilot_ids = {g["name"]: g["id"] for g in (pilot or {}).get("genomes", [])}
    # the panel's files, one a sequence, in the reference's order: chr1 ... chr22, chrX
    order = ["chr%d" % i for i in range(1, 23)] + ["chrX"]
    vcfs, panel = [], {}
    for ch in order:
        sub = os.path.join(a.vcf_dir, "%s.12.vcf.gz" % ch)
        if not os.path.exists(sub):
            die("missing %s: run the prepare stage's subsetting first" % sub)
        vcfs.append(os.path.abspath(sub))
    for line in open(os.path.join(a.vcf_dir, "panel_files.txt")):
        ch, name = line.split()
        panel[ch] = name
    sources = {panel[ch]: sums.get(panel[ch], "") for ch in order}
    if any(not v for v in sources.values()):
        die("no SHA-256 recorded for %s: run the fetch stage" % ", ".join(k for k, v in sources.items() if not v))
    genomes = []
    for s in samples:
        r = ped[s]
        sex = {"1": "male", "2": "female"}.get(r["Sex"])
        if sex is None:
            die("%s: the pedigree file gives sex %r, neither 1 (male) nor 2 (female): chrX cannot be read without it"
                % (s, r["Sex"]))
        meta = {"dataset": "1000 Genomes Project (IGSR), 30x high-coverage, phased SNV/INDEL/SV panel 20220422",
                "consent": "open access (IGSR data reuse policy)", "source": a.panel_url, "sources_sha256": sources,
                "population": r["Population"], "superpopulation": r["Superpopulation"], "family": r["FamilyID"],
                "father": r["FatherID"], "mother": r["MotherID"], "sex": sex,
                "sequences": "chr1-chr22 and chrX, the panel's (it has no chrY, chrM or other sequence)"}
        if s in pilot_ids:
            meta["supersedes"] = pilot_ids[s]
        g = {"name": s, "sample": s, "vcf": vcfs, "meta": meta}
        if sex == "male":
            g["haploid"] = ["chrX"]
        genomes.append(g)
    with open(os.path.join(a.work, "genomes.json"), "w") as f:
        json.dump({"par": GRCH38_PAR, "genomes": genomes}, f, indent=1)
    ameta = {"assembly": "GRCh38 (GCA_000001405.15), no-alt analysis set, UCSC sequence names", "source": a.ref_url,
             "source_sha256": sums.get(os.path.basename(a.ref_url), "")}
    if a.exclude:
        ameta["left_out"] = {x: ("the Epstein-Barr virus sequence the analysis set adds; not part of GRCh38" if x == "chrEBV" else
                                 "left out") for x in a.exclude.split(",")}
    if pilot:
        ameta["supersedes"] = pilot["assembly"]["id"]
    with open(os.path.join(a.work, "assembly-meta.json"), "w") as f:
        json.dump(ameta, f, indent=1)
    release = {}
    if a.uniprot_headers and os.path.exists(a.uniprot_headers):
        for line in open(a.uniprot_headers, errors="replace"):
            k, _, v = line.partition(":")
            if k.strip().lower() in ("x-uniprot-release", "x-uniprot-release-date"):
                release[k.strip().lower()] = v.strip()
    gmeta = {"annotation": "GENCODE release 50, comprehensive, reference chromosomes", "annotation_source": a.gtf_url,
             "annotation_sha256": sums.get(os.path.basename(a.gtf_url), ""),
             "proteins": "UniProtKB/Swiss-Prot reviewed human entries", "proteins_licence": "CC BY 4.0",
             "uniprot_release": release.get("x-uniprot-release", ""), "uniprot_release_date": release.get("x-uniprot-release-date", ""),
             "gene_names": "HGNC complete set", "gene_names_licence": "CC0"}
    with open(os.path.join(a.work, "genes-meta.json"), "w") as f:
        json.dump(gmeta, f, indent=1)
    for g in genomes:
        m = g["meta"]
        print("%-8s %-6s %s %s family %-7s %s%s" % (g["name"], m["sex"], m["population"], m["superpopulation"], m["family"],
                                                 "chrX carried once" if g.get("haploid") else "chrX as two haplotypes",
                                                 "; supersedes %s…" % m["supersedes"][:12] if "supersedes" in m else ""))
    return 0


# ----------------------------------------------------------------------------- compare with the pilot
def cmd_compare(a) -> int:
    pilot = json.load(open(a.pilot))
    seq = a.sequence
    blocking, notes = [], []
    with Pack(a.pack) as pk:
        gs = Genomes(pk)
        p_seq = pilot["assembly"]["sequences"].get(seq)
        if p_seq is None:
            die("the pilot's assembly has no sequence %s" % seq)
        if seq not in gs.members:
            die("the pack's assembly has no sequence %s" % seq)
        sid, n, _ = gs.members[seq]
        if "0x" + sid.hex() != p_seq["id"] or n != p_seq["n"]:
            blocking.append("%s: the pack's reference sequence is 0x%s (%d bases), the pilot's %s (%d bases)" % (
                seq, sid.hex(), n, p_seq["id"], p_seq["n"]))
        else:
            print("ok   %s reference: the same sequence (%s, %d bases)" % (seq, p_seq["id"][:18] + "…", n))
        layers = gs._layers()
        for k, name in LAYER_NAMES.items():
            mine = layers.get((seq, k))
            theirs = pilot["assembly"]["layers"].get("%s/%d" % (seq, k))
            if theirs is None and mine is None:
                continue
            if theirs is None or mine is None or mine[0] != theirs["count"] or "0x" + mine[1].hex() != theirs["top"]:
                notes.append("%s %s layer differs from the pilot's (it is written anew; the pilot's stays with the pilot)" % (seq, name))
            else:
                print("ok   %s %s layer: the same objects" % (seq, name))
        keys = ("hap", "base_n", "delta_count", "delta_top", "result_n", "result_id", "snv", "ins", "del", "complex")
        for pg in pilot["genomes"]:
            name = pg["name"]
            if name not in gs.genomes:
                notes.append("the pilot's genome %s is not in the pack" % name)
                continue
            mine = sorted((r for r in gs.manifest(name) if r["name"] == seq), key=lambda r: r["hap"])
            mine = [dict(r, delta_top="0x" + r["delta_top"].hex(), result_id="0x" + r["result_id"].hex()) for r in mine]
            theirs = sorted((r for r in pg["records"] if r["name"] == seq), key=lambda r: r["hap"])
            diff = [(k, [r[k] for r in theirs], [r[k] for r in mine]) for k in keys
                    if [r[k] for r in theirs] != [r[k] for r in mine]]
            if diff:
                blocking.append("%s %s: %s" % (name, seq, "; ".join("%s pilot %s, pack %s" % (k, t, m) for k, t, m in diff)))
            else:
                print("ok   %s %s: %d haplotype(s), the same deltas and haplotype ids as the pilot's (%s)" % (
                    name, seq, len(mine), ", ".join("%d edits" % (r["snv"] + r["ins"] + r["del"] + r["complex"]) for r in mine)))
        extra = sorted(set(gs.genomes) - {g["name"] for g in pilot["genomes"]})
        if extra:
            notes.append("genomes not in the pilot: %s" % ", ".join(extra))
    for x in notes:
        print("note %s" % x)
    for x in blocking:
        print("DIFF %s" % x)
    if blocking:
        print("The pack does not hold %s as the pilot wrote it: chr21 would be written again, differently. Find out why "
              "(another panel file, another bcftools subset) before pushing." % seq)
        return 2
    print("%s as the pilot wrote it: its objects are on chain already and will not be sent again." % seq)
    return 0


# ----------------------------------------------------------------------------- cost
def cmd_cost(a) -> int:
    plan_path = os.path.join(a.out, "plan.jsonl")
    entries, cur = [], {"name": "the reference, layers, genes and proteins; the assembly", "calls": 0, "objects": 0,
                        "bytes": 0, "gas": 0}
    with open(plan_path) as f:
        for line in f:
            c = json.loads(line)
            cur["calls"] += 1
            cur["objects"] += c.get("objects", 0)
            cur["bytes"] += c.get("bytes", 0)
            cur["gas"] += c["gas"]
            if c["fn"] in ("addAssembly", "addGenome"):
                if c["fn"] == "addGenome":
                    cur["name"] = "genome %s" % c["args"][2]
                entries.append(cur)
                cur = {"name": "", "calls": 0, "objects": 0, "bytes": 0, "gas": 0}
    if cur["calls"]:
        entries.append(dict(cur, name=cur["name"] or "(after the last entry)"))
    price = float(a.gwei) * 1e9
    print("%-60s %7s %10s %9s %10s %10s" % ("part of the plan (in the order it is written)", "calls", "objects", "MB", "Ggas", "L1"))
    tot = {"calls": 0, "objects": 0, "bytes": 0, "gas": 0}
    for e in entries:
        print("%-60s %7d %10d %9.1f %10.2f %10.1f" % (e["name"][:60], e["calls"], e["objects"], e["bytes"] / 1e6, e["gas"] / 1e9,
                                                     e["gas"] * price / 1e18))
        for k in tot:
            tot[k] += e[k]
    print("%-60s %7d %10d %9.1f %10.2f %10.1f" % ("all", tot["calls"], tot["objects"], tot["bytes"] / 1e6, tot["gas"] / 1e9,
                                                 tot["gas"] * price / 1e18))
    print("at %g gwei; gas from the contracts' measured costs (each estimate at least what the chain uses). Objects the chain"
          " holds already (the pilot's chr21) are left out when pushed." % float(a.gwei))
    if a.rpc and a.sender:
        from gl1seq.chain import Rpc
        rpc = Rpc(a.rpc)
        bal = int(rpc("eth_getBalance", a.sender, "latest"), 16)
        print("%s holds %.1f L1%s" % (a.sender, bal / 1e18, "" if bal >= tot["gas"] * price else
                                      ": less than the plan; the push writes entry by entry and stops when the balance runs out "
                                      "(what it wrote stays readable; fund the account and run push again)"))
    return 0


# ----------------------------------------------------------------------------- a man's chrX, against his genotypes
SEX_HET_SHARE = 0.3          # heterozygous genotypes among a man's chrX variant ones, outside the PARs, at most
                             # (a woman's chrX: about half and more of them)
SEX_HET_MIN = 10             # and at least this many before it says anything


def cmd_sexcheck(a) -> int:
    with open(os.path.join(a.out, "report.json")) as f:
        rep = json.load(f)
    with open(a.genomes) as f:
        once = {g["name"]: g.get("haploid") or [] for g in json.load(f)["genomes"]}
    bad = checked = 0
    for g in rep["genomes"]:
        for seq in once.get(g["name"], []):
            st = next((v for v in g.get("vcf_stats", {}).values() if seq in v.get("haploid_sequences", [])), None)
            if st is None:
                bad += 1
                print("SUSPECT %s %s: carried once by genomes.json, but no file of it was read as one copy" % (g["name"], seq))
                continue
            checked += 1
            het = st["skipped"].get("heterozygous_haploid", 0)
            alt = st.get("haploid_genotypes", 0)
            par = st["skipped"].get("heterozygous_par", 0)
            share = het / (het + alt) if het + alt else 0.0
            line = ("%s %s: one copy; %d alternate genotypes, %d heterozygous outside the pseudoautosomal regions (%.2f%%), "
                    "%d inside them" % (g["name"], seq, alt, het, 100 * share, par))
            if het >= SEX_HET_MIN and share > SEX_HET_SHARE:
                bad += 1
                print("SUSPECT " + line + ": as many heterozygous genotypes as two copies give. The pedigree file says this "
                      "sample carries %s once: check the sample and the file before pushing." % seq)
            else:
                print("ok   " + line)
    print("%d sequence(s) carried once checked against the genotypes: %s" % (checked, "as expected" if not bad else "%d SUSPECT" % bad))
    return 2 if bad else 0


# ----------------------------------------------------------------------------- the pack's entries on chain
def cmd_entries(a) -> int:
    from gl1seq.genome.chain_source import Chain
    Chain.BATCH = 1
    chain = Chain(a.rpc, a.registry)
    with Pack(a.pack) as pk:
        h = pk.header
    on = {e["id"].lower(): e for e in chain.assemblies() + chain.genomes()}
    bad = 0
    for kind, rows in (("assembly", h["assemblies"]), ("genome", h["genomes"])):
        for e in rows:
            g = on.get(e["id"].lower())
            if g is None:
                bad += 1
                print("MISSING %s %s (%s)" % (kind, e["name"], e["id"]))
                continue
            keys = ["top", "count", "name", "meta"] + (["layers_top", "layers_count"] if kind == "assembly" else ["assembly_id"])
            diff = [k for k in keys if str(e[k]).lower() != str(g[k]).lower()]
            if diff or g["status"] != 0:
                bad += 1
                print("DIFF    %s %s (%s): %s" % (kind, e["name"], e["id"], ", ".join(diff + (["status %d" % g["status"]] if g["status"] else []))))
            else:
                print("ok      %s %s (%s…)" % (kind, e["name"], e["id"][:14]))
    print("%d entries of the pack: %s" % (len(h["assemblies"]) + len(h["genomes"]), "all in the registry, active" if not bad else "%d not" % bad))
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pilot")
    p.add_argument("--rpc", required=True)
    p.add_argument("--registry", required=True)
    p.add_argument("--assembly", default=PILOT_ASSEMBLY)
    p.add_argument("--out", required=True)
    p = sub.add_parser("inputs")
    p.add_argument("--work", required=True)
    p.add_argument("--ped", required=True)
    p.add_argument("--vcf-dir", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--sums", required=True)
    p.add_argument("--panel-url", required=True)
    p.add_argument("--ref-url", required=True)
    p.add_argument("--gtf-url", required=True)
    p.add_argument("--uniprot-headers")
    p.add_argument("--pilot")
    p.add_argument("--exclude", default="")
    p = sub.add_parser("compare")
    p.add_argument("--pack", required=True)
    p.add_argument("--pilot", required=True)
    p.add_argument("--sequence", default="chr21")
    p = sub.add_parser("cost")
    p.add_argument("--out", required=True)
    p.add_argument("--gwei", default="50")
    p.add_argument("--rpc")
    p.add_argument("--from", dest="sender")
    p = sub.add_parser("sexcheck")
    p.add_argument("--out", required=True)
    p.add_argument("--genomes", required=True)
    p = sub.add_parser("entries")
    p.add_argument("--rpc", required=True)
    p.add_argument("--registry", required=True)
    p.add_argument("--pack", required=True)
    a = ap.parse_args(argv)
    return {"pilot": cmd_pilot, "inputs": cmd_inputs, "compare": cmd_compare, "cost": cmd_cost, "entries": cmd_entries,
            "sexcheck": cmd_sexcheck}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
