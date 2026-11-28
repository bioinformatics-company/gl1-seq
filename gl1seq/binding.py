"""Execution binding for reuse (SPEC 15.7; THEORY 14.9, conditions of the reuse contract).

Merging records of an old run into a new run's output is right only when both runs executed the
same program, version and options (apart from inputs, outputs, regions and threads), for the same
samples, under the same header definitions; otherwise an old record can silently change meaning: an
old genotype under a new sample's name, or a tag the new header defines differently. These checks
compare what the programs themselves write in their headers.

SAM: the aligner's @PG line (the first one: program, version, options of CL), the @RG lines (read
groups and their samples), and the programs that processed the file afterwards (later @PG lines),
of which sorting and plain format conversion (samtools sort, collate, and view without filters,
regions or tag edits) and gsq's own merge leave the records as they were.

VCF: the sample columns (names and order), the ##INFO, ##FORMAT, ##FILTER and ##ALT definitions,
##fileformat, ##source, and every ##...Version and ##...Command line (options, without inputs,
outputs, regions, threads and dates).

Files that define the computation (bcftools' ploidy, samples and group files) are compared by
content, not by name: the command line shows only their paths, so the original analysis' manifest
must record each one (role "caller-file") and the new run's file must have the same SHA-256.

A mismatch is refused (BindingError). A header that names no program cannot be checked: the step
then refuses too, unless the user accepts the condition explicitly, and the result says which way
each condition was settled ("checked", "renamed", "unchecked by request"). Accepting unchecked
tools (programs, versions, options, the files that define them) never waives samples, read groups
or header definitions. What is checked is what the files say about their runs: metadata, not proof
that a particular executable ran."""
from __future__ import annotations

import re
from typing import Dict, List, Optional, Sequence, Tuple


class BindingError(ValueError):
    pass


# ----------------------------------------------------------------------------- command lines
# minimap2 2.28 (main.c): short options that take a value, long options that take one, and options
# that change neither alignments nor their order (threads, output file, verbosity, I/O threads,
# allocator and diagnostic printing)
_MM2_SHORT_ARG = set("wkKtrfvgGIdTsxpMnzABbOEmNuRFCoeUJ")
_MM2_LONG_ARG = {
    "bucket-bits", "mb-size", "seed", "max-chain-skip", "min-dp-len", "cost-non-gt-ag", "frag", "secondary",
    "end-bonus", "splice-flank", "end-seed-pen", "heap-sort", "dual", "max-clip-ratio", "min-occ-floor",
    "lj-min-ratio", "score-N", "split-prefix", "cap-sw-mem", "max-qlen", "max-chain-iter", "junc-bed", "junc-bonus",
    "chain-gap-scale", "alt", "alt-drop", "mask-len", "cap-kalloc", "q-occ-frac", "chain-skip-scale", "rmq-inner",
    "max-intron-len", "min-count", "min-chain-score", "mask-level", "min-dp-score"}
_MM2_IGNORE = {"-t", "-o", "-v", "-2", "--no-kalloc", "--print-qname", "--cap-kalloc"}

# options of other programs whose values name inputs, outputs or regions, or that change only speed
# or encoding: left out with their values
_DROP_WITH_VALUE = {"-o", "--output", "-O", "--output-type", "-r", "--regions", "-R", "--regions-file", "-t",
                    "--targets", "-T", "--targets-file", "--threads", "-@"}
_DROP_ALONE = {"-W", "--write-index", "--no-version"}
# bcftools options whose value is a file that defines the computation: bound by content (`semantic_files`)
SEMANTIC_FILE_OPTIONS = {
    "mpileup": {"-G", "--read-groups", "-S", "--samples-file"},
    "call": {"--ploidy-file", "-S", "--samples-file", "-G", "--group-samples"},
}
SEMANTIC_FILE = "<semantic-file>"
_PATH = re.compile(r"(/|\.(bam|cram|sam|bcf|vcf|gz|bgz|fa|fasta|fna|fai|mmi|bed|txt|fq|fastq|tsv|csv|bai|csi|crai)$)",
                   re.IGNORECASE)
_DATE = re.compile(r"(;\s*Date=.*$|,?\s*Date=\"[^\"]*\")")


def _getopt(tokens: Sequence[str], short_arg: set, long_arg: set) -> Tuple[List[Tuple[str, Optional[str]]], List[str]]:
    """POSIX/GNU-style parsing with permutation, as minimap2's ketopt does: (options, positionals)."""
    opts, pos, i = [], [], 0
    while i < len(tokens):
        t = tokens[i]
        if t == "--":
            pos.extend(tokens[i + 1:])
            break
        if t.startswith("--") and len(t) > 2:
            name, eq, val = t[2:].partition("=")
            if eq:
                opts.append(("--" + name, val))
            elif name in long_arg and i + 1 < len(tokens):
                opts.append(("--" + name, tokens[i + 1]))
                i += 1
            else:
                opts.append(("--" + name, None))
        elif t.startswith("-") and len(t) > 1:
            for j in range(1, len(t)):
                ch = t[j]
                if ch in short_arg:
                    if j + 1 < len(t):
                        opts.append(("-" + ch, t[j + 1:]))
                    elif i + 1 < len(tokens):
                        opts.append(("-" + ch, tokens[i + 1]))
                        i += 1
                    else:
                        opts.append(("-" + ch, ""))
                    break
                opts.append(("-" + ch, None))
        else:
            pos.append(t)
        i += 1
    return opts, pos


def normalize_command(program: str, command: str) -> List[str]:
    """The options of a command line that decide its output, as a list of strings: for minimap2,
    every option but threads, output file and diagnostics, -x first (minimap2 applies the preset
    before the other options), without the positional reference and read files; for other programs,
    the tokens without the date bcftools appends, without options naming outputs, regions or thread
    counts (and their values), and with every token that names a file replaced by <file>."""
    command = _DATE.sub("", command.strip())
    tokens = command.split()
    if tokens and tokens[0].rsplit("/", 1)[-1] == program:
        tokens = tokens[1:]
    if program == "minimap2":
        opts, _ = _getopt(tokens, _MM2_SHORT_ARG, _MM2_LONG_ARG)
        opts = [o for o in opts if o[0] not in _MM2_IGNORE]
        opts = [o for o in opts if o[0] == "-x"] + [o for o in opts if o[0] != "-x"]
        return [k if v is None else "%s %s" % (k, v) for k, v in opts]
    out, skip, semantic = [], False, False
    sem_opts = SEMANTIC_FILE_OPTIONS.get(program, set())
    for t in tokens:
        if skip:
            skip = False
            continue
        if semantic:
            semantic = False
            out.append(SEMANTIC_FILE)
            continue
        name = t.split("=", 1)[0]
        if t in sem_opts:
            out.append(t)
            semantic = True
            continue
        if name in sem_opts and "=" in t:
            out.append(name + "=" + SEMANTIC_FILE)
            continue
        if t in _DROP_WITH_VALUE:
            skip = True
            continue
        if name in _DROP_WITH_VALUE or name in _DROP_ALONE or (len(t) > 2 and t[:2] in {"-O", "-o", "-@"}):
            continue
        t = "<file>" if _PATH.search(t) else t
        if t == "<file>" and out and out[-1] == "<file>":
            continue                                 # a list of input files of any length (bcftools concat)
        out.append(t)
    return out


def semantic_files(program: str, command: str) -> List[Tuple[str, str]]:
    """The (option, path) pairs of a command line whose files define the computation
    (SEMANTIC_FILE_OPTIONS), in order."""
    sem_opts = SEMANTIC_FILE_OPTIONS.get(program, set())
    tokens = _DATE.sub("", command.strip()).split()
    out, i = [], 0
    while i < len(tokens):
        t = tokens[i]
        name = t.split("=", 1)[0]
        if t in sem_opts and i + 1 < len(tokens):
            out.append((t, tokens[i + 1]))
            i += 2
            continue
        if name in sem_opts and "=" in t:
            out.append((name, t.split("=", 1)[1]))
        i += 1
    return out


# ----------------------------------------------------------------------------- SAM
def sam_header(path: str) -> dict:
    """The parts of a SAM header that binding compares: @HD fields, @SQ fields, @RG lines (sorted),
    and @PG fields in order."""
    hd: Dict[str, str] = {}
    sq, rg, pg = [], [], []
    with open(path, "rb") as f:
        for raw in f:
            if not raw.startswith(b"@"):
                break
            line = raw.rstrip(b"\r\n").decode(errors="replace")
            kv = dict(x.split(":", 1) for x in line.split("\t")[1:] if ":" in x)
            tag = line[:3]
            if tag == "@HD":
                hd = kv
            elif tag == "@SQ":
                sq.append(kv)
            elif tag == "@RG":
                rg.append(line)
            elif tag == "@PG":
                pg.append(kv)
    return {"hd": hd, "sq": sq, "rg": sorted(rg), "pg": pg}


_SAMTOOLS_VIEW_OK_ARG = {"-O", "--output-fmt", "-o", "--output", "-@", "--threads", "-T", "--reference", "-t",
                         "--fai-reference", "--output-fmt-option"}
_SAMTOOLS_VIEW_OK_FLAG = {"-h", "--with-header", "-b", "--bam", "-C", "--cram", "-S", "-u", "--uncompressed", "-1",
                          "--fast", "--write-index", "--no-PG"}


def _program_name(kv: dict) -> str:
    pn = kv.get("PN") or kv.get("ID", "")
    return pn.split(".")[0].split("-")[0] if not kv.get("PN") else pn


def record_preserving(kv: dict) -> bool:
    """Whether a program that processed a SAM file left every record as it was (order aside):
    samtools sort and collate; samtools view without options that filter, select regions or edit
    records (one input file); gsq's merge."""
    pn = _program_name(kv)
    if pn == "gsq":
        return True
    if pn != "samtools":
        return False
    tokens = kv.get("CL", "").split()
    if tokens and tokens[0].rsplit("/", 1)[-1] == "samtools":
        tokens = tokens[1:]
    if not tokens:
        return False
    sub, rest = tokens[0], tokens[1:]
    if sub in ("sort", "collate"):
        return True
    if sub != "view":
        return False
    pos, i = [], 0
    while i < len(rest):
        t = rest[i]
        name = t.split("=", 1)[0]
        if t in _SAMTOOLS_VIEW_OK_ARG:
            i += 2
            continue
        if name in _SAMTOOLS_VIEW_OK_ARG or t in _SAMTOOLS_VIEW_OK_FLAG or (len(t) > 2 and t[:2] in {"-O", "-o", "-@"}):
            i += 1
            continue
        if t.startswith("-"):
            return False
        pos.append(t)
        i += 1
    return len(pos) <= 1


def describe_aligner(kv: dict) -> dict:
    pn = _program_name(kv)
    return {"program": pn, "version": kv.get("VN", ""), "options": normalize_command(pn, kv.get("CL", ""))}


# options that leave the declared semantics align/minimap2-sr/N valid whatever their values: output
# format, resources, read groups, and the seed of minimap2's tie hash (equal in both runs, by the
# binding); -w only thins the seeds among k-mers that are all blocked when touched; -f changes
# which frequent k-mers seed, which /2 does not rely on (it blocks touched k-mers of any frequency)
_SR_FREE = {"-a", "-t", "-o", "-2", "-K", "-R", "-Y", "-L", "-y", "-v", "--secondary", "--MD", "--cs", "--eqx",
            "--seed", "--heap-sort", "--no-kalloc", "--print-qname", "--cap-kalloc", "-w"}
MM2_INDEX_BATCH = 8_000_000_000              # minimap2 2.28's default -I: bases per index part


def mm2_num(text: str) -> Optional[int]:
    """A size as minimap2 reads it (mm_parse_num: a number with an optional K, M or G, decimal)."""
    m = re.fullmatch(r"\s*([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)([KkMmGg]?)\s*", text or "")
    if not m:
        return None
    x = float(m.group(1)) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[m.group(2).lower()]
    return int(x + 0.499)


def semantics_domain(semantics: Optional[str], aligner: dict, k: Optional[int],
                     ref_bases: Optional[int] = None) -> dict:
    """Whether an aligner run lies in the domain its declared semantics was stated and validated
    for: align/minimap2-sr/N describes minimap2 with the short-read preset (-x sr) and k-mers of
    the declared length; options that move the reference window an alignment can reach (bandwidth,
    gaps, fragment length, scoring, chaining) are outside it, so reuse is refused rather than
    assumed. `ref_bases`: the reference's length, for the index to be one part (-I, 8 G bases by
    default): with a split index minimap2 maps against each part apart and merges, which neither
    the declaration nor THEORY Proposition 22 covers. (An index built beforehand with -d keeps the
    -I it was built with, which the mapping run's program line does not show.) Returns what was
    checked; other semantics are not this module's to judge."""
    if not semantics or not semantics.startswith("align/minimap2-sr/"):
        return {"status": "not applicable"}
    if aligner["program"] != "minimap2":
        raise BindingError("%s describes minimap2, not %s" % (semantics, aligner["program"]))
    opts = [x.split(" ", 1) for x in aligner["options"]]
    presets = [v[1] if len(v) > 1 else "" for v in opts if v[0] == "-x"]
    if presets != ["sr"]:
        raise BindingError("%s describes minimap2 -x sr; the aligner ran with preset %s" % (semantics, presets or "none"))
    free = _SR_FREE | ({"-f"} if semantics.endswith("/2") else set())
    outside = []
    batch = MM2_INDEX_BATCH
    for v in opts:
        if v[0] == "-I":
            batch = mm2_num(v[1] if len(v) > 1 else "")
            if batch is None:
                outside.append(" ".join(v))
                batch = MM2_INDEX_BATCH
            continue
    if ref_bases is not None and ref_bases > batch:
        raise BindingError("the aligner's index is split into parts (-I %d bases for a reference of %d): minimap2 then "
                           "maps against each part apart, which %s does not describe" % (batch, ref_bases, semantics))
    for v in opts:
        if v[0] in ("-x", "-I"):
            continue
        if v[0] == "-k":
            if k is not None and (len(v) < 2 or v[1] != str(k)):
                raise BindingError("the aligner seeded with -k %s, the declaration with k = %s"
                                   % (v[1] if len(v) > 1 else "?", k))
            continue
        if v[0] == "-f" and v[0] in free:
            # integers keep minimap2's occurrence thresholds fixed; a fraction computes them from the
            # whole index, which any change of the reference can move (every read's seeds with it)
            if not all(x.isdigit() for x in (v[1] if len(v) > 1 else "").split(",")):
                outside.append(" ".join(v))
            continue
        if v[0] not in free:
            outside.append(" ".join(v))
    if outside:
        raise BindingError("the aligner ran with %s, outside the domain %s was validated for (minimap2 -x sr with "
                           "its window, scoring and pairing defaults): reuse would rest on an untested "
                           "assumption" % (", ".join(outside), semantics))
    return {"status": "checked", "semantics": semantics, "index_parts": 1 if ref_bases is not None else None}


def aligner_binding(old: dict, new: dict, manifest_program: Optional[dict] = None, unchecked: bool = False,
                    semantics: Optional[str] = None, k: Optional[int] = None) -> dict:
    """Refuse two SAM headers (`sam_header`) that do not name the same aligner, version and
    options, the same read groups, and the same record-changing post-processing; the old run's
    aligner may come from a manifest instead (headerless old SAM). With `semantics`, the run must
    also lie in its domain (`semantics_domain`). Returns what was compared."""
    if old["rg"] != new["rg"]:                       # never waived: records would change sample
        raise BindingError("the read groups differ (old %s; new %s): records would change sample"
                           % (old["rg"] or "none", new["rg"] or "none"))
    if unchecked:
        return {"status": "unchecked by request", "read_groups": len(new["rg"])}
    if not new["pg"]:
        raise BindingError("the new SAM names no program (@PG): give the aligner's own output, or accept the "
                           "condition with --unchecked-tools")
    a_new = describe_aligner(new["pg"][0])
    if old["pg"]:
        a_old = describe_aligner(old["pg"][0])
        source = "old SAM @PG"
    elif manifest_program:
        a_old = {"program": manifest_program.get("name", ""), "version": manifest_program.get("version", ""),
                 "options": normalize_command(manifest_program.get("name", ""), manifest_program.get("args", ""))}
        source = "manifest"
    else:
        raise BindingError("the old SAM names no program (@PG) and no manifest names one: the aligner cannot be "
                           "compared; accept the condition with --unchecked-tools")
    for key in ("program", "version", "options"):
        if a_old[key] != a_new[key]:
            raise BindingError("the aligner's %s differs between the old run (%s: %s) and the new one (%s): reuse "
                               "assumes the same program, version and options" % (key, source, a_old[key], a_new[key]))
    post_old = [describe_aligner(kv) for kv in old["pg"][1:] if not record_preserving(kv)]
    post_new = [describe_aligner(kv) for kv in new["pg"][1:] if not record_preserving(kv)]
    if post_old != post_new:
        raise BindingError("the files were processed differently after alignment (old %s; new %s)" % (post_old, post_new))
    ref_bases = max(sum(int(x.get("LN", 0) or 0) for x in h["sq"]) for h in (old, new))
    return {"status": "checked", "aligner": a_new, "old_from": source, "read_groups": len(new["rg"]),
            "post_processing": post_new, "domain": semantics_domain(semantics, a_new, k, ref_bases or None)}


# ----------------------------------------------------------------------------- VCF
_DEF = re.compile(r"^##(INFO|FORMAT|FILTER|ALT)=<ID=([^,>]+)")
_PROG = re.compile(r"^##([A-Za-z0-9_.-]+?)(Version|Command|CommandLine)=(.*)$")


def vcf_header(path: str) -> dict:
    """The parts of a VCF header that binding compares: sample names (in order), the definitions
    (kind, ID) -> line, ##fileformat, ##source lines, and the program lines ##<name>Version and
    ##<name>Command(Line)."""
    defs: Dict[Tuple[str, str], str] = {}
    programs: Dict[str, str] = {}
    fileformat, source, samples, has_chrom = None, [], None, False
    with open(path, "rb") as f:
        for raw in f:
            if not raw.startswith(b"#"):
                break
            line = raw.rstrip(b"\r\n").decode(errors="replace")
            if line.startswith("#CHROM"):
                cols = line.split("\t")
                samples = cols[9:] if len(cols) > 9 else []
                has_chrom = True
                continue
            m = _DEF.match(line)
            if m:
                defs[(m.group(1), m.group(2))] = line
                continue
            if line.startswith("##fileformat="):
                fileformat = line[13:]
                continue
            if line.startswith("##source="):
                source.append(line[9:])
                continue
            m = _PROG.match(line)
            if m:
                programs[m.group(1) + m.group(2)] = m.group(3)
    return {"defs": defs, "programs": programs, "fileformat": fileformat, "source": sorted(source),
            "samples": samples if has_chrom else None}


def _line_program(key: str, value: str) -> str:
    prog = key[:-len("CommandLine")] if key.endswith("CommandLine") else key[:-len("Command")]
    head = value.split()[0] if value.split() else ""
    # bcftools writes the subcommand first (##bcftools_callCommand=call -mv ...; ##bcftoolsCommand=mpileup ...)
    return head if prog.startswith("bcftools") else prog


def _norm_program_line(key: str, value: str) -> object:
    if key.endswith("Version"):
        return value.strip()
    return normalize_command(_line_program(key, value), value)


def _file_digest(path: str, base: Optional[str]) -> Optional[str]:
    import hashlib
    import os
    full = path if os.path.isabs(path) or not base else os.path.join(base, path)
    try:
        h = hashlib.sha256()
        with open(full, "rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        return h.hexdigest()
    except OSError:
        return None


def _recorded_digest(path: str, old_files: Optional[Dict[str, str]]) -> Optional[str]:
    """The SHA-256 the original analysis' manifest records for a file its command line names: by
    the path as written, else by its file name."""
    import os
    if not old_files:
        return None
    if path in old_files:
        return old_files[path]
    return old_files.get(os.path.basename(path))


def caller_binding(old: dict, new: dict, rename: Optional[Dict[str, str]] = None, unchecked: bool = False,
                   old_files: Optional[Dict[str, str]] = None, new_base: Optional[str] = None) -> dict:
    """Refuse two VCF headers (`vcf_header`) whose samples differ (names and order; `rename`
    maps old sample names to new ones, an explicit choice), whose INFO, FORMAT, FILTER or ALT
    definitions or file format differ, or whose program lines (versions; commands without inputs,
    outputs, regions and dates) differ; with none, the caller cannot be compared and the step
    refuses unless `unchecked`. A file that defines the calls (SEMANTIC_FILE_OPTIONS) is compared
    by content: `old_files` maps the paths the original analysis' manifest records (role
    "caller-file") to their SHA-256, and the new run's file, read under `new_base` when its path is
    relative, must have the same digest. The old records keep their meaning under the new header
    only then."""
    so, sn = old["samples"] or [], new["samples"] or []
    mapped = [rename.get(s, s) for s in so] if rename else list(so)
    if mapped != sn:
        raise BindingError("the sample columns differ (old %s; new %s): old genotypes would be written under other "
                           "samples' names%s" % (so, sn, "" if rename else "; if they are the same samples named "
                                                 "differently, say so with --rename-sample OLD=NEW"))
    if rename:
        unused = sorted(set(rename) - set(so))
        if unused:
            raise BindingError("--rename-sample names samples the old VCF does not have: %s" % unused)
    if old["fileformat"] != new["fileformat"]:
        raise BindingError("the VCF versions differ (old %s; new %s)" % (old["fileformat"], new["fileformat"]))
    if old["defs"] != new["defs"]:
        diff = sorted("%s/%s" % k for k in set(old["defs"]) | set(new["defs"])
                      if old["defs"].get(k) != new["defs"].get(k))
        raise BindingError("the header definitions differ for %s: old records would be read under other "
                           "definitions" % ", ".join(diff[:8]))
    res = {"samples": sn, "renamed": dict(rename) if rename else None, "definitions": len(new["defs"])}
    if unchecked:
        res["status"] = "unchecked by request"
        return res
    if old["source"] != new["source"]:
        raise BindingError("the ##source lines differ (old %s; new %s)" % (old["source"], new["source"]))
    keys = set(old["programs"]) | set(new["programs"])
    if not keys:
        raise BindingError("neither VCF names the program that wrote it (##...Version, ##...Command): the caller "
                           "cannot be compared; accept the condition with --unchecked-tools")
    norm = {}
    for k in sorted(keys):
        a, b = old["programs"].get(k), new["programs"].get(k)
        if a is None or b is None:
            raise BindingError("##%s is in only one of the VCF headers (old %s; new %s)" % (k, a, b))
        na, nb = _norm_program_line(k, a), _norm_program_line(k, b)
        if na != nb:
            raise BindingError("##%s differs between the old and new calls (old %s; new %s): reuse assumes the same "
                               "caller, version and options" % (k, na, nb))
        norm[k] = na
    files = []
    for k in sorted(keys):
        if k.endswith("Version"):
            continue
        prog = _line_program(k, new["programs"][k])
        for (opt, p_old), (_, p_new) in zip(semantic_files(_line_program(k, old["programs"][k]), old["programs"][k]),
                                            semantic_files(prog, new["programs"][k])):
            d_old = _recorded_digest(p_old, old_files)
            if d_old is None:
                raise BindingError("##%s reads %s %s, a file that defines the calls, and the original analysis' "
                                   "manifest does not record it (gsq manifest make --file caller-file=PATH): its "
                                   "content cannot be compared; accept the condition with --unchecked-tools"
                                   % (k, opt, p_old))
            d_new = _file_digest(p_new, new_base)
            if d_new is None:
                raise BindingError("##%s reads %s %s, which cannot be read here to compare its content; run where it "
                                   "can, or accept the condition with --unchecked-tools" % (k, opt, p_new))
            if d_new != d_old:
                raise BindingError("##%s: %s %s has other content than the file of the original analysis: the calls "
                                   "would be computed under another definition" % (k, opt, p_new))
            files.append({"line": k, "option": opt, "sha256": d_new})
    res.update({"status": "checked", "programs": norm, "semantic_files": files})
    return res
