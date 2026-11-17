"""B15: one complete scientific workflow — collaborative curation of a reference, annotation
migration, and independently verifiable derived proteins (human chr21, GENCODE, gnomAD, UniProt).

Two curators (or agents) correct GRCh38 chr21 on branches of one repository, through the service
layer an agent uses (gl1seq.api.Service):

* curator A corrects coding positions where the reference carries the minor allele (gnomAD r2.1.1
  AF > 0.5 inside GENCODE CDS), plus three corrections that deliberately disagree with B
  (simulated, to exercise conflict handling);
* curator B corrects every site genome-wide where the reference allele is rare (AF > 0.99).

The branches are merged (conflicts reported, then resolved in A's favour), GENCODE CDS coordinates
are migrated through the recorded edits, and every protein is derived again from the curated
reference: the CDS as a piece table over the chromosome (a splice certificate), reverse-complemented
and translated with certified receipts (recomputation). A third party then verifies every
certificate without the repository, and the translations of the original reference are checked
against the UniProt human reference proteome.

What the workflow measures: commit, merge and liftover latency; certificate sizes for a sparse
(coding) and a dense (genome-wide) curation; how annotation coordinates move; which proteins
change; verification cost. What it does not claim: that the corrected alleles are biologically
preferable for any particular use (they are the gnomAD major alleles), or that lifted coordinates
are homologous features (THEORY §10).

Run: GSQ_DATA=... B15_GTF=.../chr21_gencode.gtf python3 -I b15_workflow.py   (~5 min)
"""
import gzip
import json
import os
import random
import shutil
import statistics
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CHR21, DATA, GNOMAD21, PROTEOME, save  # noqa: E402

from gl1seq import binary as BIN  # noqa: E402
from gl1seq import certify as C  # noqa: E402
from gl1seq import delta as DL  # noqa: E402
from gl1seq import splice as S  # noqa: E402
from gl1seq.api import Service  # noqa: E402
from gl1seq.repo import hx  # noqa: E402

GTF = os.environ.get("B15_GTF") or os.path.join(DATA, "genomics/homo_sapiens/genome/chr21/sequence/chr21_gencode.gtf")


def parse_gtf(path):
    tx = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 9 or t[2] not in ("CDS", "start_codon", "stop_codon"):
                continue
            attrs = {}
            for kv in t[8].strip().split(";"):
                kv = kv.strip()
                if kv:
                    k, _, v = kv.partition(" ")
                    attrs[k] = v.strip('"')
            if attrs.get("transcript_type") != "protein_coding":
                continue
            r = tx.setdefault(attrs["transcript_id"], {"id": attrs["transcript_id"], "gene": attrs.get("gene_name"),
                                                       "strand": t[6], "cds": [], "start": False, "stop": False,
                                                       "phase": None})
            if t[2] == "CDS":
                s, e = int(t[3]) - 1, int(t[4])
                r["cds"].append((s, e, int(t[7]) if t[7] != "." else 0))
            elif t[2] == "start_codon":
                r["start"] = True
            else:
                r["stop"] = True
    out = []
    for r in tx.values():
        r["cds"].sort()
        first = r["cds"][0] if r["strand"] == "+" else r["cds"][-1]
        r["phase"] = first[2]
        r["cds"] = [(s, e) for s, e, _ in r["cds"]]
        r["complete"] = r["start"] and r["stop"] and r["phase"] == 0
        out.append(r)
    return out


def read_uniprot(path):
    seqs, cur = set(), []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    seqs.add("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    if cur:
        seqs.add("".join(cur))
    return seqs


def gnomad_sites(path, codes, offset_check=True):
    """Biallelic PASS sites as (pos0, ref, alt, af); REF checked against the reference."""
    letters = "-ACMGRSVTWYHKDBN"
    out, bad = [], 0
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.split("\t", 8)
            if t[6] != "PASS" or "," in t[4]:
                continue
            af = None
            for kv in t[7].split(";"):
                if kv.startswith("AF="):
                    af = float(kv[3:])
                    break
            if af is None:
                continue
            p = int(t[1]) - 1
            ref, alt = t[3], t[4]
            if "".join(letters[c] for c in codes[p:p + len(ref)]) != ref.upper():
                bad += 1
                continue
            out.append((p, ref, alt, af))
    return out, bad


def non_overlapping(edits):
    out, last = [], -1
    for e in sorted(edits, key=lambda x: x["pos"]):
        if e["pos"] > last:
            out.append(e)
            last = e["pos"] + e["del"]
    return out


def main():
    t_all = time.perf_counter()
    res = {"inputs": {"chr21": CHR21, "gtf": GTF, "gnomad": GNOMAD21, "uniprot": PROTEOME}}
    work = tempfile.mkdtemp()
    svc = Service(os.path.join(work, "curation.gsq"), allow_paths=[DATA, os.path.dirname(CHR21)])
    repo = svc.repo
    # ---------------------------------------------------------------- 1. the reference
    t0 = time.perf_counter()
    a = svc.add(fasta_path=CHR21, message="GRCh38 chr21 (hs38DH)", branch="main",
                meta={"source": "nf-core/test-datasets hs38DH.chr21.fa.gz", "role": "reference"})
    name = a["sequences"][0]["name"]
    v0 = a["commit"]
    sid0 = bytes.fromhex(a["sequences"][0]["id"][2:])
    res["reference"] = {"name": name, "id": hx(sid0), "n": repo.seq_info(sid0)["n"], "import_s": time.perf_counter() - t0,
                        "commit": v0, "refget": svc.aliases(hx(sid0)).get("refget")}
    codes0 = repo.codes(sid0)
    print("reference", res["reference"], flush=True)

    # ---------------------------------------------------------------- 2. annotation and baseline proteins
    tx = parse_gtf(GTF)
    complete = [r for r in tx if r["complete"]]
    uniprot = read_uniprot(PROTEOME)
    res["annotation"] = {"protein_coding_transcripts": len(tx), "complete_cds": len(complete),
                         "cds_segments": sum(len(r["cds"]) for r in tx), "uniprot_sequences": len(uniprot)}

    def protein_of(sid, segs, strand, certify=True):
        """CDS = piece table over the chromosome (certified), then revcomp/translate (certified)."""
        T = repo.seq_tree(sid)
        pieces = [S.Ref(T, s, e) for s, e in segs]
        r = repo.splice(pieces, store=True)
        art = {"cds": hx(r.tree.id), "cds_len": r.tree.n}
        if certify:
            cert = C.certify(repo.get, pieces, r.tree)
            art["cds_certificate"] = cert
        cur = hx(r.tree.id)
        if strand == "-":
            d = svc.derive("revcomp", [cur], certify=certify)
            cur = d["output"]
            if certify:
                art["revcomp_receipt"] = d["certified_receipt"]
        d = svc.derive("translate", [cur], frame=0, table=1, to_stop=False, certify=certify)
        if certify:
            art["translate_receipt"] = d["certified_receipt"]
        art["protein_id"] = d["output"]
        art["protein"] = svc.get(d["output"], 0, None)["sequence"]
        return art

    t0 = time.perf_counter()
    base = {}
    for r in complete:
        base[r["id"]] = protein_of(sid0, r["cds"], r["strand"])
    t_base = time.perf_counter() - t0
    prots = [base[r["id"]]["protein"] for r in complete]
    res["baseline_proteins"] = {
        "transcripts": len(complete), "seconds": t_base,
        "start_with_M": sum(p[:1] == "M" for p in prots),
        "no_internal_stop": sum("*" not in p for p in prots),
        "exact_uniprot_match": sum(p in uniprot for p in prots),
        "cds_lengths_multiple_of_3": sum(base[r["id"]]["cds_len"] % 3 == 0 for r in complete),
    }
    print("baseline", res["baseline_proteins"], flush=True)

    # ---------------------------------------------------------------- 3. curation on two branches
    sites, ref_mismatch = gnomad_sites(GNOMAD21, codes0)
    cds_iv = sorted((s, e) for r in tx for s, e in r["cds"])

    def in_cds(p):
        import bisect
        i = bisect.bisect_right(cds_iv, (p, float("inf"))) - 1
        return any(cds_iv[j][0] <= p < cds_iv[j][1] for j in range(max(0, i - 3), min(len(cds_iv), i + 2)))

    def edit_of(p, ref, alt):
        return {"pos": p, "del": len(ref), "ins": alt.upper()}

    ed_a = non_overlapping([edit_of(p, rf, al) for p, rf, al, af in sites if af > 0.5 and in_cds(p)])
    ed_b = non_overlapping([edit_of(p, rf, al) for p, rf, al, af in sites if af > 0.99])
    # three simulated disagreements: positions B corrects, where A writes another base
    rnd = random.Random(15)
    b_snvs = [e for e in ed_b if e["del"] == 1 and len(e["ins"]) == 1 and not in_cds(e["pos"])]
    disagree = []
    for e in rnd.sample(b_snvs, 3):
        other = next(x for x in "ACGT" if x != e["ins"] and x != "ACGT"[[1, 2, 4, 8].index(codes0[e["pos"]])])
        disagree.append({"pos": e["pos"], "del": 1, "ins": other})
    ed_a = non_overlapping(ed_a + disagree)
    res["curation"] = {"gnomad_sites_used": len(sites), "gnomad_ref_mismatches": ref_mismatch,
                       "curator_a_edits": len(ed_a), "curator_a_simulated_disagreements": 3,
                       "curator_b_edits": len(ed_b),
                       "curator_b_indels": sum(1 for e in ed_b if e["del"] != len(e["ins"]))}
    svc.branch("curator-a", v0)
    svc.branch("curator-b", v0)
    out = {}
    for who, eds, meta in (("a", ed_a, {"agent": "curator-a", "evidence": "gnomAD r2.1.1 AF>0.5 in GENCODE CDS",
                                        "simulated_disagreements": 3}),
                           ("b", ed_b, {"agent": "curator-b", "evidence": "gnomAD r2.1.1 AF>0.99 genome-wide"})):
        t0 = time.perf_counter()
        e = svc.edit("curator-%s:%s" % (who, name), eds, message="correct rare reference alleles (%s)" % who,
                     branch="curator-%s" % who, meta=meta, certify=True)
        dt = time.perf_counter() - t0
        cert = e["certificate"]
        t1 = time.perf_counter()
        ver = C.verify_certificate(cert)
        tv = time.perf_counter() - t1
        rt = repo.load_rtree(bytes.fromhex(e["edit_script"][2:]))
        delta_bytes = sum(len(x) for x in rt.records)
        out[who] = {"edits": len(eds), "commit": e["commit"], "edit_s": dt, "certificate_object_bytes": ver["bytes"],
                    "certificate_binary_bytes": len(BIN.encode_certificate(cert)),
                    "certificate_compact_bytes": len(BIN.encode_certificate_compact(cert)), "certificate_objects": ver["nodes"] + ver["leaves"],
                    "certificate_pieces": ver["pieces"], "symbols_compared": ver["symbols_compared"], "walk_steps": ver["steps"],
                    "verify_s": tv, "delta_id": e["edit_script"], "delta_record_bytes": delta_bytes, "delta_records": len(rt.records),
                    "sequence": e.get("sequence")}
        # the other way to check the change: a recipient who holds the original rebuilds the result
        # from the delta alone with the splice engine and compares ids (no certificate needed)
        t2 = time.perf_counter()
        base_t = repo.seq_tree(sid0)
        script = DL.canonicalize(repo.delta_edits(bytes.fromhex(e["edit_script"][2:])), base_t.n)
        rebuilt = S.apply_edits(repo.get, base_t, [(x.pos, x.dellen, x.ins) for x in script])
        out[who]["store_assisted_verify_s"] = time.perf_counter() - t2
        out[who]["store_assisted_ids_match"] = (e.get("sequence") is None or rebuilt.tree.id.hex() == e["sequence"][2:])
        print("curator", who, {k: v for k, v in out[who].items() if k not in ("commit",)}, flush=True)
    res["curation"]["branches"] = out

    # ---------------------------------------------------------------- 4. merge
    t0 = time.perf_counter()
    m1 = svc.merge("curator-a", "curator-b", message="merge curators")
    t_conf = time.perf_counter() - t0
    t0 = time.perf_counter()
    m2 = svc.merge("curator-a", "curator-b", message="merge curators (A preferred on conflicts)", prefer="ours",
                   branch="curator-a")
    t_merge = time.perf_counter() - t0
    svc.branch("main", m2["commit"], expected=v0)
    merged_sid = repo.resolve_seq("main:" + name)
    res["merge"] = {"conflicts_reported": len(m1["conflicts"]), "first_commit": m1.get("commit"),
                    "conflict_entries": m1["conflicts"][:3], "detect_s": t_conf, "merge_s": t_merge,
                    "commit": m2["commit"], "sequence": hx(merged_sid), "n": repo.seq_info(merged_sid)["n"]}
    print("merge", {k: v for k, v in res["merge"].items() if k != "conflict_entries"}, flush=True)

    # one certificate for the whole curated history: v0 -> merged
    t0 = time.perf_counter()
    script = repo.diff(sid0, merged_sid)
    hist = repo.certify_edit(sid0, script, merged_sid)
    t_hc = time.perf_counter() - t0
    hv = C.verify_certificate(hist)
    res["history_certificate"] = {"edits": len(script), "object_bytes": hv["bytes"], "binary_bytes": len(BIN.encode_certificate(hist)),
                                  "compact_bytes": len(BIN.encode_certificate_compact(hist)),
                                  "certify_s": t_hc, "objects": hv["nodes"] + hv["leaves"],
                                  "sequence_bytes_2bit": res["reference"]["n"] // 4}

    # a light client's view: the verifiable history of chr21 along main (SPEC §10.4)
    from gl1seq.history import verify_history
    t0 = time.perf_counter()
    hb = svc.history("main:" + name)
    t_hb = time.perf_counter() - t0
    hb_json = json.dumps(hb).encode()
    t0 = time.perf_counter()
    hv2 = verify_history(json.loads(hb_json), trusted_root=hx(sid0))
    t_hv = time.perf_counter() - t0
    res["history_bundle"] = {"commits": hv2["commits"], "changes": hv2["changes"], "json_bytes": len(hb_json),
                             "certificate_object_bytes": hb["certificate_bytes"], "make_s": t_hb, "verify_s": t_hv,
                             "head_sequence": hv2["sequence"]}
    print("history bundle", res["history_bundle"], flush=True)

    # ---------------------------------------------------------------- 5. annotation migration
    t0 = time.perf_counter()
    segs = [(r["id"], s, e) for r in complete for s, e in r["cds"]]
    strict = svc.liftover(hx(sid0), hx(merged_sid), [[s, e] for _, s, e in segs], strict=True)["intervals"]
    loose = svc.liftover(hx(sid0), hx(merged_sid), [[s, e] for _, s, e in segs], strict=False)["intervals"]
    t_lift = time.perf_counter() - t0
    moved = sum(1 for (_, s, e), m in zip(segs, loose) if m is not None and m[0] != s)
    res["liftover"] = {"cds_segments": len(segs), "strict_exact": sum(m is not None for m in strict),
                       "edited_inside": sum(m is None for m in strict), "unmapped_loose": sum(m is None for m in loose),
                       "coordinates_moved": moved, "seconds": t_lift}
    lifted = {}
    for (tid, s, e), m in zip(segs, loose):
        lifted.setdefault(tid, []).append(tuple(m) if m else None)

    # ---------------------------------------------------------------- 6. proteins from the curated reference
    t0 = time.perf_counter()
    cur = {}
    changed = {"identical": 0, "substitutions": 0, "length_changed": 0, "unmappable": 0}
    examples = []
    for r in complete:
        segs2 = lifted[r["id"]]
        if any(x is None for x in segs2):
            changed["unmappable"] += 1
            continue
        art = protein_of(merged_sid, segs2, r["strand"])
        cur[r["id"]] = art
        p0, p1 = base[r["id"]]["protein"], art["protein"]
        if p0 == p1:
            changed["identical"] += 1
        elif len(p0) == len(p1):
            changed["substitutions"] += 1
            diffs = [(i + 1, p0[i], p1[i]) for i in range(len(p0)) if p0[i] != p1[i]]
            if len(examples) < 12 and r["gene"] not in {e["gene"] for e in examples}:
                examples.append({"transcript": r["id"], "gene": r["gene"], "changes": ["%s%d%s" % (x, i, y) for i, x, y in diffs[:5]],
                                 "uniprot_before": p0 in uniprot, "uniprot_after": p1 in uniprot})
            changed.setdefault("genes_with_substitutions", set()).add(r["gene"])
        else:
            changed["length_changed"] += 1
    changed["genes_with_substitutions"] = sorted(changed.get("genes_with_substitutions", set()))
    res["curated_proteins"] = {**changed, "seconds": time.perf_counter() - t0, "examples": examples,
                               "exact_uniprot_match_after": sum(cur[k]["protein"] in uniprot for k in cur)}
    print("curated proteins", {k: v for k, v in res["curated_proteins"].items() if k != "examples"}, flush=True)

    # ---------------------------------------------------------------- 7. a third party verifies everything
    t0 = time.perf_counter()
    sizes, nver = [], 0
    for art in list(base.values()) + list(cur.values()):
        s = C.verify_certificate(art["cds_certificate"])
        sizes.append(("cds", s["bytes"]))
        for k in ("revcomp_receipt", "translate_receipt"):
            if k in art:
                C.verify_receipt_bundle(art[k])
                sizes.append((k, sum(len(x) for p in art[k]["recompute"]["proofs"] for x in p["nodes"] + p["leaves"]) // 2))
        nver += 1
    t_ver = time.perf_counter() - t0
    cds_b = [b for k, b in sizes if k == "cds"]
    res["third_party_verification"] = {"transcripts": nver, "seconds": t_ver,
                                       "cds_certificate_bytes_median": statistics.median(cds_b),
                                       "cds_certificate_bytes_max": max(cds_b),
                                       "receipt_bytes_median": statistics.median([b for k, b in sizes if k != "cds"])}
    # range proofs of gene regions on the curated reference
    genes = {}
    for r in tx:
        g = genes.setdefault(r["gene"], [10 ** 12, 0])
        g[0] = min(g[0], r["cds"][0][0])
        g[1] = max(g[1], r["cds"][-1][1])
    rp = []
    for gname in ("APP", "SOD1", "RUNX1", "DYRK1A", "CBS"):
        if gname in genes:
            s, e = genes[gname]
            m = svc.liftover(hx(sid0), hx(merged_sid), [[s, e]], strict=False)["intervals"][0]
            p = svc.prove(hx(merged_sid), m[0], m[1])
            rp.append({"gene": gname, "span": m[1] - m[0], "object_bytes": p["bytes"], "binary_bytes": len(BIN.encode_proof(p))})
    res["gene_range_proofs"] = rp
    res["seconds"] = time.perf_counter() - t_all
    # keep the JSON small: drop the artifacts themselves
    save("b15_workflow", res)
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
