"""Prepare a reference genome and public genomes exactly as they will be written on chain.

    python3 -m gl1seq.genome.prepare --reference GRCh38.fa --name "GRCh38" --out OUT \
        [--genomes genomes.json] [--chromosomes chr21,chr22] [--jobs 8]

Reference: every FASTA sequence becomes its gl1-seq v3 tree (SPEC §3-§5); its lowercase runs a
leaf-aligned soft-mask layer (MASK record tree, §7, named by id in its assembly record), and its
leaves an overview layer (a LIST record tree of per-leaf length, G+C, non-ACGT and soft-masked
counts, 64 leaves a record) from which a browser draws a whole chromosome without its sequence. The
assembly is the ASSEMBLY record tree of the sequences in file order; its layers list (a LIST record
tree) gives, per sequence, the count and top of its overview and soft-mask layers, which a reader
checks against the ids (genome/README.md gives every record format).

Genomes (genomes.json: name, sample, VCF files, metadata): each sample's haplotypes become, per
reference sequence the VCF covers, the DELTA record tree of their normalized canonical edits (§8.1;
`vcf.py` says what is skipped and why), and, unless --no-results, the id of the haplotype itself
(the reference with the edits applied, built as a gl1-seq tree), so that whoever rebuilds it from
chain state can check it. A genome's manifest is a LIST record tree of one record per sequence and
haplotype. Insertions longer than 4,000 codes are stored as sequences of their own and named by id.

5.11.19 (whole genomes): `--exclude` leaves sequences out by name; a genome's `haploid` lists the
sequences it carries once (a male's chrX: one haplotype, gl1seq.genome.vcf), and genomes.json's `par`
gives their pseudoautosomal regions (0-based, half-open), counted apart; `--plan-by-entry` orders the
plan entry by entry (the reference with its layers, its sequences registered and the assembly added,
then each genome's objects and the genome added), so that a long push makes each entry readable as
soon as it is written; `--max-call-objects` lets a call carry more than 256 objects (the delta pages
of a whole genome are small, about 250 bytes). The objects, entries and final state are the same in
either order.

Outputs in OUT: `genome.gsqpack` (every object and the registry's entries, for the genome browser),
`plan.jsonl` (the transactions, in order, with the objects they carry and their gas estimates;
--calldata adds each call's calldata), `state.json` (the contracts' state after the plan, from the
Python mirror of the contracts: addresses, counts, entries, a digest of every storage slot and
code) and `report.json` (sizes, variants, gas).
"""
from __future__ import annotations

import argparse
import json
import mmap
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

from .. import __version__
from ..alphabet import normalize as normalize_letters
from ..delta import Edit, apply as apply_edits, build_delta, result_length
from ..fasta import read_fasta_full
from ..hashing import K, u64
from ..records import KIND_LIST, KIND_MASK, assembly_record, build_rtree, mask_track
from ..tree import build as build_tree
from . import genes as GN
from . import onchain as OC
from .pack import PackWriter
from .vcf import VcfReader, counts

PROFILE_DNA = 1
PROFILE_PROTEIN = 3
LAYER_OVERVIEW = 1            # layer kinds in the assembly's layers list
LAYER_MASK = 2                # the soft-mask layer its assembly record names by id (here with its top)
OVERVIEW_LEAVES = 64          # leaves per overview record
C, G = 2, 4                   # nuc codes (SPEC §2: "-ACMGRSVTWYHKDBN")
ACGT = (1, 2, 4, 8)
DEFAULT_DEPLOYER = bytes.fromhex("1000000000000000000000000000000000000001")


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


# ----------------------------------------------------------------------------- record formats
def overview_records(codes, cuts: Sequence[int], runs: Sequence[Tuple[int, int]]) -> List[bytes]:
    """count:u8 | count x (L:u16 | gc:u16 | non_acgt:u16 | masked:u16), 64 leaves a record."""
    per, s, ri = [], 0, 0
    for c in cuts:
        seg = codes[s:c]
        acgt = sum(seg.count(x) for x in ACGT)
        m = 0
        while ri < len(runs) and runs[ri][0] + runs[ri][1] <= s:
            ri += 1
        k = ri
        while k < len(runs) and runs[k][0] < c:
            m += max(0, min(runs[k][0] + runs[k][1], c) - max(runs[k][0], s))
            k += 1
        per.append((c - s, seg.count(C) + seg.count(G), (c - s) - acgt, m))
        s = c
    out = []
    for i in range(0, len(per), OVERVIEW_LEAVES):
        chunk = per[i:i + OVERVIEW_LEAVES]
        out.append(bytes([len(chunk)]) + b"".join(a.to_bytes(2, "big") + b.to_bytes(2, "big") + n.to_bytes(2, "big")
                                                  + m.to_bytes(2, "big") for a, b, n, m in chunk))
    return out


def layer_record(name: str, layer: int, count: int, top: bytes) -> bytes:
    """0x01 | name_len:u8 | name | layer:u8 | count:u64 | top:32"""
    nb = name.encode("ascii")
    return b"\x01" + bytes([len(nb)]) + nb + bytes([layer]) + u64(count) + top


def manifest_record(name: str, hap: int, base_n: int, delta_count: int, delta_top: bytes, result_n: int,
                    result_id: bytes, c: Dict[str, int]) -> bytes:
    """0x01 | name_len:u8 | name | hap:u8 | base_n:u64 | delta_count:u64 | delta_top:32 |
    result_n:u64 | result_id:32 | snv:u32 | ins:u32 | del:u32 | complex:u32"""
    nb = name.encode("ascii")
    return (b"\x01" + bytes([len(nb)]) + nb + bytes([hap]) + u64(base_n) + u64(delta_count) + delta_top
            + u64(result_n) + result_id + b"".join(c[k].to_bytes(4, "big") for k in ("snv", "ins", "del", "complex")))


def parse_manifest_record(r: bytes) -> dict:
    if r[0] != 1:
        raise ValueError("manifest record version %d" % r[0])
    ln = r[1]
    name = r[2:2 + ln].decode("ascii")
    o = 2 + ln
    hap = r[o]
    base_n = int.from_bytes(r[o + 1:o + 9], "big")
    dc = int.from_bytes(r[o + 9:o + 17], "big")
    dt = r[o + 17:o + 49]
    rn = int.from_bytes(r[o + 49:o + 57], "big")
    rid = r[o + 57:o + 89]
    cs = [int.from_bytes(r[o + 89 + 4 * i:o + 93 + 4 * i], "big") for i in range(4)]
    if len(r) != o + 105:
        raise ValueError("manifest record of %d bytes" % len(r))
    return {"name": name, "hap": hap, "base_n": base_n, "delta_count": dc, "delta_top": dt, "result_n": rn,
            "result_id": rid, "snv": cs[0], "ins": cs[1], "del": cs[2], "complex": cs[3]}


# ----------------------------------------------------------------------------- objects
def add_tree(pack: PackWriter, t, family: int, tally: Optional[dict] = None) -> Tuple[int, int]:
    """Every object of a sequence tree (family 1-3) or record tree (16): (new objects, new bytes).
    `tally` adds them up, with their estimated gas (onchain.object_gas plus their calldata)."""
    added = nb = gas = 0
    for lvl, items in enumerate(t.levels):
        for h, _ in items:
            b = t.objects[h]
            if pack.add(h, b, lvl, family):
                added += 1
                nb += len(b)
                fn = "putNodes" if lvl else ("putPages" if family == OC.FAM_REC else "putLeaves")
                gas += OC.object_gas(fn, b) + OC.calldata_gas(b) + 16 * 64
    if tally is not None:
        tally["objects"] = tally.get("objects", 0) + added
        tally["bytes"] = tally.get("bytes", 0) + nb
        tally["gas"] = tally.get("gas", 0) + gas
    return added, nb


@dataclass
class Sequences:
    profiles: List[int] = field(default_factory=list)
    tops: List[bytes] = field(default_factory=list)
    ids: Dict[bytes, Tuple[int, int, bytes]] = field(default_factory=dict)
    groups: List[int] = field(default_factory=list)       # 5.11.19: the plan part that registers each
    _at: Dict[bytes, int] = field(default_factory=dict)

    def add(self, profile: int, n: int, top: bytes, sid: bytes, group: int = 0) -> None:
        if sid not in self.ids:
            self.ids[sid] = (profile, n, top)
            self._at[sid] = len(self.tops)
            self.profiles.append(profile)
            self.tops.append(top)
            self.groups.append(group)
        else:
            k = self._at[sid]
            self.groups[k] = min(self.groups[k], group)


# ----------------------------------------------------------------------------- haplotype results
_CODES: Dict[str, object] = {}


def _codes(path: str):
    """The reference codes of a sequence, mapped read-only (shared by the build processes)."""
    m = _CODES.get(path)
    if m is None:
        if os.path.getsize(path):
            with open(path, "rb") as f:
                m = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        else:
            m = b""
        _CODES[path] = m
    return m


def _release_codes() -> None:
    for m in _CODES.values():
        if isinstance(m, mmap.mmap):
            m.close()
    _CODES.clear()


def _result(args) -> Tuple[int, bytes, bytes]:
    """(n, top, id) of the reference sequence at `path` with `edits` applied."""
    path, edits = args
    codes = apply_edits(_codes(path), edits)
    t = build_tree(codes, PROFILE_DNA)
    return t.n, t.top, t.id


# ----------------------------------------------------------------------------- the pipeline
def prepare(reference: str, out: str, name: str, genomes: Sequence[dict] = (), chromosomes: Optional[Sequence[str]] = None,
            assembly_meta: Optional[dict] = None, mask: bool = True, overview: bool = True, results: bool = True,
            jobs: int = 1, deployer: bytes = DEFAULT_DEPLOYER, max_tx_bytes: int = 900_000,
            max_tx_gas: int = 900_000_000, with_calldata: bool = False, log=print,
            annotation: Optional[str] = None, hgnc: Optional[str] = None, uniprot: Optional[str] = None,
            annotation_meta: Optional[dict] = None, exclude: Optional[Sequence[str]] = None,
            par: Optional[Dict[str, Sequence[Tuple[int, int]]]] = None, plan_by_entry: bool = False,
            max_call_objects: int = 256) -> dict:
    t0 = time.time()
    os.makedirs(out, exist_ok=True)
    work = os.path.join(out, "work")
    os.makedirs(work, exist_ok=True)
    pack = PackWriter(os.path.join(out, "genome.gsqpack"))
    seqs = Sequences()
    report = {"tool": "gl1seq %s" % __version__, "reference": {"path": os.path.basename(reference), "sequences": []},
              "genomes": []}
    parts: Dict[str, dict] = {"reference sequences": {}, "soft-mask layers": {}, "overview layers": {}, "assembly and layer lists": {},
                              "gene layers": {}, "gene index": {}, "proteins": {}, "inserted sequences (by reference)": {}}
    want = set(chromosomes) if chromosomes else None
    drop = set(exclude or ())
    left_out: List[str] = []

    # --- the reference -------------------------------------------------------------------------
    asm_records, layer_records, code_paths, lengths = [], [], {}, {}
    pack.group = 0
    for nm, desc, raw in read_fasta_full(reference):
        if (want is not None and nm not in want) or nm in drop:
            if nm in drop:
                left_out.append(nm)
            continue
        codes, runs = normalize_letters(raw, "dna")
        del raw
        t = build_tree(codes, PROFILE_DNA)
        new, nb = add_tree(pack, t, OC.FAM_NUC, parts["reference sequences"])
        seqs.add(PROFILE_DNA, t.n, t.top, t.id)
        entry = {"name": nm, "n": t.n, "id": t.id.hex(), "top": t.top.hex(), "leaves": len(t.cuts), "depth": t.depth,
                 "objects_new": new, "bytes_new": nb, "masked_runs": len(runs)}
        mask_id = None
        if mask and runs:
            mt = build_rtree(KIND_MASK, mask_track(t.cuts, runs))
            add_tree(pack, mt, OC.FAM_REC, parts["soft-mask layers"])
            mask_id = mt.id
            layer_records.append(layer_record(nm, LAYER_MASK, mt.count, mt.top))
            entry["mask"] = {"id": mt.id.hex(), "records": mt.count}
        if overview:
            ov = build_rtree(KIND_LIST, overview_records(codes, t.cuts, runs))
            add_tree(pack, ov, OC.FAM_REC, parts["overview layers"])
            layer_records.append(layer_record(nm, LAYER_OVERVIEW, ov.count, ov.top))
            entry["overview"] = {"id": ov.id.hex(), "records": ov.count}
        asm_records.append(assembly_record(nm, t.id, t.n, mask_id))
        p = os.path.join(work, "%s.codes" % "".join(c if c.isalnum() or c in "._-" else "_" for c in nm))
        with open(p, "wb") as f:
            f.write(codes)
        code_paths[nm], lengths[nm] = p, t.n
        report["reference"]["sequences"].append(entry)
        log("reference %s: %d bases, %d leaves, depth %d (%.0f s)" % (nm, t.n, len(t.cuts), t.depth, time.time() - t0))
        del codes, t
    if not asm_records:
        raise SystemExit("no sequence of %s was selected" % reference)
    asm = build_rtree(1, asm_records)
    add_tree(pack, asm, OC.FAM_REC, parts["assembly and layer lists"])
    if annotation:
        report["genes"] = _gene_layers(pack, annotation, hgnc, uniprot, annotation_meta or {}, code_paths, layer_records, parts, log, t0)
    layers = build_rtree(KIND_LIST, layer_records) if layer_records else None
    if layers is not None:
        add_tree(pack, layers, OC.FAM_REC, parts["assembly and layer lists"])
    missing = sorted(drop - set(left_out))
    if missing:
        raise SystemExit("--exclude names %s, which %s does not hold" % (", ".join(missing), reference))
    ameta = dict(assembly_meta or {})
    ameta.setdefault("fasta", os.path.basename(reference))
    ameta.setdefault("sequences", len(asm_records))
    ameta.setdefault("bases", sum(lengths.values()))
    ameta_s = canonical_json(ameta)

    # --- the genomes ---------------------------------------------------------------------------
    def codes_of(chrom: str):
        p = code_paths.get(chrom)
        return _codes(p) if p else None

    gentries: Dict[str, dict] = {}
    gidx = {}                                    # 5.11.19: each genome's part of the plan (1, 2, ...)
    for g in genomes:
        if g["name"] in gentries:
            raise SystemExit("genome %s is listed twice" % g["name"])
        gentries[g["name"]] = {"g": g, "records": [], "stats": None, "entries": []}
        gidx[g["name"]] = len(gidx) + 1
    by_file: Dict[Tuple[str, ...], List[dict]] = {}
    for g in genomes:
        by_file.setdefault(tuple(g["vcf"]), []).append(g)
    pool = None
    if results and jobs > 1 and genomes:
        import multiprocessing as mp
        pool = mp.get_context("fork").Pool(jobs)
    try:
        for files, gs in by_file.items():
            samples = [g.get("sample", g["name"]) for g in gs]
            for path in files:
                rd = VcfReader(path, samples, all_filters=any(g.get("all_filters") for g in gs),
                               haploid={smp: g.get("haploid") or () for g, smp in zip(gs, samples)}, par=par)
                for chrom, per_sample in rd.chromosomes(codes_of):
                    tasks, pending = [], []
                    for g, smp in zip(gs, samples):
                        ce = per_sample[smp]
                        pack.group = gidx[g["name"]]
                        for hap, edits in sorted(ce.haplotypes.items()):
                            def by_ref(ins: bytes, _grp=pack.group) -> bytes:
                                tt = build_tree(ins, PROFILE_DNA)
                                add_tree(pack, tt, OC.FAM_NUC, parts["inserted sequences (by reference)"])
                                seqs.add(PROFILE_DNA, tt.n, tt.top, tt.id, _grp)
                                return tt.id
                            d = build_delta(edits, "nuc", by_ref=by_ref)
                            add_tree(pack, d, OC.FAM_REC, parts.setdefault("genome " + g["name"], {}))
                            pending.append((g, chrom, hap, edits, d))
                            tasks.append((code_paths[chrom], edits))
                    if results:
                        res = pool.map(_result, tasks, chunksize=1) if pool else [_result(t) for t in tasks]
                    else:
                        res = [(result_length(lengths[chrom], p[3]), None, bytes(32)) for p in pending]
                    for (g, ch, hap, edits, d), (rn, _rt, rid) in zip(pending, res):
                        c = counts(edits)
                        ge = gentries[g["name"]]
                        ge["records"].append(manifest_record(ch, hap, lengths[ch], d.count, d.top, rn, rid, c))
                        ge["entries"].append(dict(chrom=ch, hap=hap, delta=d.id.hex(), delta_records=d.count,
                                                  result=rid.hex(), result_n=rn, **c))
                    log("genomes %s %s: %d haplotypes (%.0f s)" % (os.path.basename(path), chrom, len(pending), time.time() - t0))
                for g, smp in zip(gs, samples):
                    st = gentries[g["name"]].setdefault("vcf_stats", {})
                    st[os.path.basename(path)] = rd.stats[smp].to_json()
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    manifests = []
    for gname, ge in gentries.items():
        g = ge["g"]
        recs = ge["records"]
        man = build_rtree(KIND_LIST, recs)
        pack.group = gidx[gname]
        add_tree(pack, man, OC.FAM_REC, parts.setdefault("genome " + gname, {}))
        meta = dict(g.get("meta") or {})
        meta.setdefault("sample", g.get("sample", gname))
        meta["vcf"] = [os.path.basename(p) for p in g["vcf"]]
        meta["haplotypes"] = "GT order (bcftools consensus -H 1 / -H 2); unphased heterozygous genotypes counted"
        if g.get("haploid"):
            meta["haplotypes"] += ("; one haplotype of %s, carried once: an allele taken where every allele of the genotype is "
                                   "that allele, heterozygous genotypes skipped and counted (in the pseudoautosomal regions "
                                   "apart)" % ", ".join(g["haploid"]))
        meta["normalization"] = "gl1-seq SPEC 8.2: trimmed, indels left-aligned, never into the previous edit"
        meta["vcf_stats"] = ge.get("vcf_stats", {})
        meta["results"] = bool(results)
        manifests.append((gname, man, canonical_json(meta)))
        report["genomes"].append({"name": gname, "manifest": man.id.hex(), "records": man.count, "entries": ge["entries"],
                                  "vcf_stats": ge.get("vcf_stats", {})})

    # --- the chain: plan, run on the mirror, state -------------------------------------------
    local = OC.LocalChain(deployer)
    local.store.keep_code = False
    local.store.keep_events = False
    plan_path = os.path.join(out, "plan.jsonl")
    summary: Dict[str, dict] = {}
    ncalls, gas_total = 0, 0
    order = sorted(pack.index.items(), key=lambda kv: kv[1][0])            # insertion order

    def object_groups(objs) -> List[Tuple[str, List[bytes]]]:
        """Leaves, pages, then nodes level by level (children before their parents)."""
        out_ = [("putLeaves", [o for o, e in objs if e[2] == 0 and e[3] != OC.FAM_REC]),
                ("putPages", [o for o, e in objs if e[2] == 0 and e[3] == OC.FAM_REC])]
        for lvl in sorted({e[2] for _, e in objs if e[2] > 0}):
            out_.append(("putNodes", [o for o, e in objs if e[2] == lvl]))
        return out_
    with open(plan_path, "w") as pf:
        def emit(c: OC.Call, ids: Optional[List[bytes]] = None) -> None:
            nonlocal ncalls, gas_total
            local.apply(c)
            line = c.to_json()
            if not with_calldata:
                line.pop("calldata")
            line["calldata_bytes"] = len(c.calldata)
            line["calldata_keccak"] = "0x" + K(c.calldata).hex()
            if ids is not None:
                line["ids"] = ["0x" + i.hex() for i in ids]
            elif c.fn == "registerSequences":
                line["args"] = [c.args[0], ["0x" + t.hex() for t in c.args[1]]]
            else:
                line["args"] = ["0x" + a.hex() if isinstance(a, bytes) else a for a in c.args]
            pf.write(json.dumps(line) + "\n")
            d = summary.setdefault(c.fn, {"calls": 0, "objects": 0, "bytes": 0, "gas": 0, "calldata_bytes": 0})
            d["calls"] += 1
            d["objects"] += c.objects
            d["bytes"] += c.nbytes
            d["gas"] += c.gas
            d["calldata_bytes"] += len(c.calldata)
            ncalls += 1
            gas_total += c.gas

        def emit_objects(objs) -> None:
            for fn, ids in object_groups(objs):
                batch_ids: List[bytes] = []
                batch: List[bytes] = []
                for oid in ids:
                    batch_ids.append(oid)
                    batch.append(pack.read(oid))
                    if len(batch) >= max(4096, max_call_objects):
                        for c, cids in _calls_with_ids(fn, batch, batch_ids, max_tx_bytes, max_tx_gas, ncalls == 0, max_call_objects):
                            emit(c, cids)
                        batch, batch_ids = [], []
                for c, cids in _calls_with_ids(fn, batch, batch_ids, max_tx_bytes, max_tx_gas, ncalls == 0, max_call_objects):
                    emit(c, cids)

        def emit_sequences(group: Optional[int]) -> None:
            ps = [p for p, g in zip(seqs.profiles, seqs.groups) if group is None or g == group]
            ts = [t for t, g in zip(seqs.tops, seqs.groups) if group is None or g == group]
            for c in OC.plan_sequences(ps, ts):
                emit(c)

        def emit_assembly() -> bytes:
            emit(OC.call_assembly(asm.top, layers.top if layers else bytes(32), name, ameta_s))
            a_id = local.registry.assemblies[-1].id
            assert a_id == asm.id, "the registry computes another assembly id"
            return a_id

        if not plan_by_entry:
            emit_objects(order)
            emit_sequences(None)
            aid = emit_assembly()
            for gname, man, meta_s in manifests:
                emit(OC.call_genome(aid, man.top, gname, meta_s))
                assert local.registry.genomes[-1].id == man.id
        else:
            # 5.11.19: entry by entry: the reference (its objects, its sequences, the assembly), then each
            # genome (its objects, the sequences its deltas insert by reference, the genome)
            by_group: Dict[int, list] = {}
            for o, e in order:
                by_group.setdefault(e[4], []).append((o, e))
            del order
            emit_objects(by_group.pop(0, []))
            emit_sequences(0)
            aid = emit_assembly()
            log("plan: the reference, %d calls (%.0f s)" % (ncalls, time.time() - t0))
            for gname, man, meta_s in manifests:
                k = gidx[gname]
                emit_objects(by_group.pop(k, []))
                emit_sequences(k)
                emit(OC.call_genome(aid, man.top, gname, meta_s))
                assert local.registry.genomes[-1].id == man.id
                log("plan: genome %s, %d calls so far (%.0f s)" % (gname, ncalls, time.time() - t0))
            if by_group:
                raise AssertionError("objects of no entry in the plan: groups %s" % sorted(by_group))

    st = local.store
    state = {"deployer": "0x" + deployer.hex(), "store": "0x" + st.address.hex(), "registry": "0x" + local.registry.address.hex(),
             "objects": st.object_count, "stored_bytes": st.stored_bytes, "sequences": local.registry.sequence_count,
             "state_digest": local.state_digest(),
             "assemblies": [_entry_json(a) for a in local.registry.assemblies],
             "genomes": [_entry_json(g) for g in local.registry.genomes]}
    with open(os.path.join(out, "state.json"), "w") as f:
        json.dump(state, f, indent=1)
    plan_summary = {"calls": ncalls, "gas": gas_total, "by_function": summary,
                    "max_tx_bytes": max_tx_bytes, "max_tx_gas": max_tx_gas, "max_call_objects": max_call_objects,
                    "order": "by entry" if plan_by_entry else "by kind"}
    header = {
        "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "tool": "gl1seq %s" % __version__,
        "assemblies": state["assemblies"], "genomes": state["genomes"],
        "sequences": [["0x" + sid.hex(), p, n, "0x" + t.hex()] for sid, (p, n, t) in seqs.ids.items()],
        "chain": {"deployer": state["deployer"], "store": state["store"], "registry": state["registry"],
                  "state_digest": state["state_digest"], "plan": plan_summary},
    }
    pack.close(header)
    report.update({"parts": {k: v for k, v in parts.items() if v}, "objects": st.object_count, "object_bytes": st.stored_bytes, "plan": plan_summary,
                   "state_digest": state["state_digest"], "assembly": asm.id.hex(), "seconds": round(time.time() - t0, 1)})
    with open(os.path.join(out, "report.json"), "w") as f:
        json.dump(report, f, indent=1)
    _release_codes()
    for p in code_paths.values():
        os.remove(p)
    try:
        os.rmdir(work)
    except OSError:
        pass
    log("%d objects, %.1f MB, %d calls, %.2f billion gas (estimate); state %s…" % (
        st.object_count, st.stored_bytes / 1e6, ncalls, gas_total / 1e9, state["state_digest"][:16]))
    return report


def _gene_layers(pack, annotation: str, hgnc: Optional[str], uniprot: Optional[str], meta: dict, code_paths: Dict[str, str],
                 layer_records: List[bytes], parts: Dict[str, dict], log, t0: float) -> dict:
    """Gene layers (one per sequence with genes), the gene index and the proteins (genome/README.md)."""
    import hashlib
    from ..alphabet import PROTEIN

    def sha(p):
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        return h.hexdigest()
    by_seq, stats = GN.read_annotation(annotation, code_paths.keys())
    names = GN.read_hgnc(hgnc) if hgnc else {}
    entries = GN.read_uniprot(uniprot) if uniprot else []
    up_by_gene: Dict[str, List[dict]] = {}
    for e in entries:
        if e["gene"]:
            up_by_gene.setdefault(e["gene"], []).append(e)
    rep = {"annotation": os.path.basename(annotation), "read": stats, "sequences": {}}
    index_rows = []
    coding_symbols = set()
    for seq in code_paths:
        genes = by_seq.get(seq)
        if not genes:
            continue
        GN.complete_cds(genes, _codes(code_paths[seq]), seq, stats)
        for g in genes:
            if not g.description:
                h = names.get(g.id.split(".")[0]) or names.get(g.symbol)
                if h and h.get("name"):
                    g.description = h["name"]
                else:
                    up = [e for e in up_by_gene.get(g.symbol, []) if e["reviewed"]] or up_by_gene.get(g.symbol, [])
                    if up and any(t.coding for t in g.transcripts):
                        g.description = up[0]["name"]
            if any(t.coding for t in g.transcripts):
                coding_symbols.add(g.symbol)
        recs = GN.gene_records(genes)
        k = 0
        for g in genes:
            index_rows.append((g.symbol, seq, g.start, g.end, g.id, k))
            k += 1 + len(g.transcripts)
        t = build_rtree(KIND_LIST, recs)
        add_tree(pack, t, OC.FAM_REC, parts["gene layers"])
        layer_records.append(layer_record(seq, GN.LAYER_GENES, t.count, t.top))
        rep["sequences"][seq] = {"genes": len(genes), "transcripts": sum(len(g.transcripts) for g in genes), "records": t.count}
    src = {"annotation": {"file": os.path.basename(annotation), "sha256": sha(annotation)}}
    if hgnc:
        src["descriptions"] = {"file": os.path.basename(hgnc), "sha256": sha(hgnc), "source": "HGNC (CC0)"}
    if uniprot:
        src["proteins"] = {"file": os.path.basename(uniprot), "sha256": sha(uniprot),
                           "source": "UniProt (CC BY 4.0): The UniProt Consortium, UniProt: the Universal Protein Knowledgebase"}
    imeta = dict(meta, sources=src, genes=len(index_rows), format="gl1seq-genes/1")
    it = build_rtree(KIND_LIST, GN.index_records(imeta, index_rows))
    add_tree(pack, it, OC.FAM_REC, parts["gene index"])
    layer_records.append(layer_record(GN.ASSEMBLY_WIDE, GN.LAYER_GENE_INDEX, it.count, it.top))
    if entries:
        rows = []
        for sym in sorted(coding_symbols):
            for e in up_by_gene.get(sym, []):
                codes, _ = normalize_letters(e["sequence"], "protein")
                pt = build_tree(codes, PROFILE_PROTEIN)
                add_tree(pack, pt, OC.FAM_AA, parts["proteins"])
                rows.append(dict(e, n=pt.n, top=pt.top))
        pmeta = {"sources": {"proteins": src.get("proteins")}, "proteins": len(rows), "format": "gl1seq-proteins/1",
                 "selection": "UniProt entries whose gene name (GN) is the symbol of a coding gene of the annotation"}
        ptree = build_rtree(KIND_LIST, GN.protein_records(pmeta, rows))
        add_tree(pack, ptree, OC.FAM_REC, parts["proteins"])
        layer_records.append(layer_record(GN.ASSEMBLY_WIDE, GN.LAYER_PROTEINS, ptree.count, ptree.top))
        rep["proteins"] = len(rows)
    log("genes: %d genes, %d transcripts (%d coding) on %d sequences%s (%.0f s)" % (
        stats["genes"], stats["transcripts"], stats["coding"], len(rep["sequences"]),
        (", %d proteins" % rep.get("proteins", 0)) if entries else "", time.time() - t0))
    return rep


def _calls_with_ids(fn: str, items: List[bytes], ids: List[bytes], max_bytes: int, max_gas: int, first: bool,
                    max_items: int = 256):
    """The calls of `_object_calls`, each with the ids of the objects it carries."""
    calls = OC._object_calls(fn, items, max_bytes, max_gas, max_items, first=first)
    i = 0
    for c in calls:
        yield c, ids[i:i + c.objects]
        i += c.objects


def _entry_json(e) -> dict:
    d = {k: ("0x" + v.hex() if isinstance(v, bytes) else v) for k, v in e.__dict__.items()}
    return d


# ----------------------------------------------------------------------------- CLI
def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reference", required=True, help="FASTA (plain or gzip)")
    ap.add_argument("--name", required=True, help="the assembly's name in the registry")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genomes", help="JSON: {\"genomes\": [{\"name\", \"sample\", \"vcf\": [...], \"meta\": {...}}]}")
    ap.add_argument("--chromosomes", help="comma-separated names to keep (default: every sequence)")
    ap.add_argument("--exclude", help="comma-separated names to leave out (5.11.19)")
    ap.add_argument("--plan-by-entry", action="store_true",
                    help="order the plan entry by entry: the reference and its assembly, then each genome (5.11.19)")
    ap.add_argument("--max-call-objects", type=int, default=256, help="objects a call carries at most (default 256)")
    ap.add_argument("--assembly-meta", help="JSON object stored with the assembly (source, licence, checksums)")
    ap.add_argument("--no-mask", action="store_true", help="no soft-mask layers")
    ap.add_argument("--no-overview", action="store_true", help="no overview layers")
    ap.add_argument("--no-results", action="store_true", help="do not build the haplotypes to record their ids (faster)")
    ap.add_argument("--jobs", type=int, default=1, help="processes for the haplotype builds")
    ap.add_argument("--deployer", default="0x" + DEFAULT_DEPLOYER.hex(),
                    help="the account that deploys the contracts (store at its nonce 0, registry at 1)")
    ap.add_argument("--max-tx-bytes", type=int, default=900_000)
    ap.add_argument("--max-tx-gas", type=int, default=900_000_000)
    ap.add_argument("--calldata", action="store_true", help="write each call's calldata into plan.jsonl")
    ap.add_argument("--genes", help="gene annotation, GTF or GFF3 (GENCODE, Ensembl, RefSeq; plain or gzip)")
    ap.add_argument("--gene-names", help="HGNC complete set (hgnc_complete_set.txt): gene descriptions")
    ap.add_argument("--proteins", help="UniProt FASTA (a reference proteome): proteins of the coding genes, and descriptions")
    ap.add_argument("--genes-meta", help="JSON object stored with the gene index (annotation release, licence)")
    a = ap.parse_args(argv)
    genomes = []
    par = None
    if a.genomes:
        with open(a.genomes) as f:
            cfg = json.load(f)
        base = os.path.dirname(os.path.abspath(a.genomes))
        par = cfg.get("par") or None
        for g in cfg.get("genomes", []):
            g = dict(g)
            g["vcf"] = [p if os.path.isabs(p) else os.path.join(base, p) for p in g["vcf"]]
            genomes.append(g)
    ameta = None
    if a.assembly_meta:
        with open(a.assembly_meta) as f:
            ameta = json.load(f)
    gmeta = None
    if a.genes_meta:
        with open(a.genes_meta) as f:
            gmeta = json.load(f)
    prepare(a.reference, a.out, a.name, genomes, a.chromosomes.split(",") if a.chromosomes else None, ameta,
            mask=not a.no_mask, overview=not a.no_overview, results=not a.no_results, jobs=a.jobs,
            deployer=bytes.fromhex(a.deployer[2:] if a.deployer.startswith("0x") else a.deployer),
            max_tx_bytes=a.max_tx_bytes, max_tx_gas=a.max_tx_gas, with_calldata=a.calldata,
            annotation=a.genes, hgnc=a.gene_names, uniprot=a.proteins, annotation_meta=gmeta,
            exclude=a.exclude.split(",") if a.exclude else None, par=par, plan_by_entry=a.plan_by_entry,
            max_call_objects=a.max_call_objects)
    return 0


if __name__ == "__main__":
    sys.exit(main())
