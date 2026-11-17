#!/usr/bin/env python3
"""Build gl1-seq Studio into single files, without Node or any bundler.

The app is a graph of ES modules (ui/src/*.mjs importing the JavaScript port in ports/js). A
browser loads that graph directly when the folder is served (python3 -m http.server), but a page
opened from disk cannot import modules, and a published page should be one file. This script
links the graph into one inline module: every module becomes a function scope that returns its
exports, imports become destructuring of those scopes, and the scopes run in dependency order.
It understands the import and export forms the code uses (named imports and exports, `export *`,
re-exports, exported declarations) and refuses anything else, so a module it cannot link fails the
build instead of failing in a browser.

Outputs, in ui/dist/:
  gl1seq-studio.html           a complete page that works offline (double-click it)
  gl1seq-studio.artifact.html  the same page without the document skeleton, for hosts that add one
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "src")
DIST = os.path.join(HERE, "dist")
ENTRY = os.path.join(SRC, "app.mjs")
TITLE = "gl1-seq Studio"
FONTS = ("https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans+Condensed:wght@600"
         "&family=IBM+Plex+Sans:wght@400;500;600&display=swap")

IMPORT_RE = re.compile(r'^[ \t]*import\s+(?P<what>[^;]*?)\s+from\s+["\'](?P<src>[^"\']+)["\'][ \t]*;?', re.M | re.S)
SIDE_RE = re.compile(r'^[ \t]*import\s+["\'](?P<src>[^"\']+)["\'][ \t]*;?', re.M)
REEXPORT_RE = re.compile(r'^[ \t]*export\s+\{(?P<names>[^}]*)\}\s+from\s+["\'](?P<src>[^"\']+)["\'][ \t]*;?', re.M | re.S)
STAR_RE = re.compile(r'^[ \t]*export\s+\*\s+from\s+["\'](?P<src>[^"\']+)["\'][ \t]*;?', re.M)
LIST_RE = re.compile(r'^[ \t]*export\s+\{(?P<names>[^}]*)\}[ \t]*;?', re.M | re.S)
DECL_RE = re.compile(r'^([ \t]*)export\s+(?=(?:async\s+)?function\b|class\b|const\b|let\b|var\b)', re.M)
FUNC_RE = re.compile(r'(?:async\s+)?function\s*\*?\s*([A-Za-z_$][\w$]*)|class\s+([A-Za-z_$][\w$]*)')


class LinkError(Exception):
    pass


def declared_names(text, start):
    """Names bound by a `const/let/var` declaration that begins at `start` (top-level declarators)."""
    m = re.compile(r'(const|let|var)\s+').match(text, start)
    i, depth, names, expect = m.end(), 0, [], True
    while i < len(text):
        c = text[i]
        if c in "\"'`":
            q, i = c, i + 1
            while i < len(text) and text[i] != q:
                i += 2 if text[i] == "\\" else 1
        elif c in "([{":
            if expect and c in "[{":
                raise LinkError("destructuring exports are not supported")
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif depth == 0 and c == ";":
            break
        elif depth == 0 and c == ",":
            expect = True
        elif depth == 0 and c == "\n" and not expect:
            # a declaration may end without a semicolon at a line break whose next line is a new statement
            j = i + 1
            while j < len(text) and text[j] in " \t":
                j += 1
            if text.startswith(("export", "import", "function", "class", "const ", "let ", "var ", "//"), j):
                break
        elif expect and (c.isalpha() or c in "_$"):
            mm = re.compile(r'[A-Za-z_$][\w$]*').match(text, i)
            names.append(mm.group(0))
            i, expect = mm.end(), False
            continue
        i += 1
    return names


def parse_names(spec):
    out = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        m = re.fullmatch(r'([A-Za-z_$][\w$]*)(?:\s+as\s+([A-Za-z_$][\w$]*))?', part)
        if not m:
            raise LinkError(f"cannot read the name list item {part!r}")
        out.append((m.group(1), m.group(2) or m.group(1)))
    return out


def resolve(frm, src):
    if not src.startswith("."):
        raise LinkError(f"{os.path.relpath(frm, HERE)} imports {src!r}: only relative module paths are linked")
    return os.path.normpath(os.path.join(os.path.dirname(frm), src))


def link(entry):
    order, mods, state = [], {}, {}

    def visit(path):
        if state.get(path) == "done":
            return
        if state.get(path) == "busy":
            raise LinkError(f"import cycle through {os.path.relpath(path, HERE)}")
        state[path] = "busy"
        with open(path, encoding="utf-8") as f:
            text = f.read()
        deps = [resolve(path, m.group("src")) for r in (IMPORT_RE, SIDE_RE, REEXPORT_RE, STAR_RE)
                for m in r.finditer(text)]
        for d in deps:
            visit(d)
        mods[path] = text
        order.append(path)
        state[path] = "done"

    visit(entry)
    var = {p: f"__m{i}" for i, p in enumerate(order)}
    exported = {}                       # module -> list of (local expression, exported name)
    blocks = []
    for path in order:
        text = mods[path]
        exports, head = [], []
        if re.search(r'^[ \t]*export\s+default\b', text, re.M):
            raise LinkError(f"{os.path.relpath(path, HERE)}: `export default` is not supported")

        def imp(m):
            what, dep = m.group("what").strip(), var[resolve(path, m.group("src"))]
            if what.startswith("* as "):
                head.append(f"const {what[5:].strip()} = {dep};")
            elif what.startswith("{"):
                names = parse_names(what.strip("{} \n"))
                head.append("const { " + ", ".join(a if a == b else f"{a}: {b}" for a, b in names) + f" }} = {dep};")
            else:
                raise LinkError(f"{os.path.relpath(path, HERE)}: default imports are not supported ({what})")
            return ""

        def reexp(m):
            dep = var[resolve(path, m.group("src"))]
            for a, b in parse_names(m.group("names")):
                exports.append((f"{dep}.{a}", b))
            return ""

        def star(m):
            dep_path = resolve(path, m.group("src"))
            for expr, name in exported[dep_path]:
                exports.append((f"{var[dep_path]}.{name}", name))
            return ""

        text = REEXPORT_RE.sub(reexp, text)
        text = STAR_RE.sub(star, text)
        text = IMPORT_RE.sub(imp, text)
        text = SIDE_RE.sub("", text)

        def lst(m):
            for a, b in parse_names(m.group("names")):
                exports.append((a, b))
            return ""

        text = LIST_RE.sub(lst, text)
        # exported declarations: strip `export`, record what they bind
        out, pos = [], 0
        for m in DECL_RE.finditer(text):
            out.append(text[pos:m.start()])
            out.append(m.group(1))
            start = m.end()
            fm = FUNC_RE.match(text, start)
            if fm:
                exports.append((fm.group(1) or fm.group(2),) * 2)
            else:
                for nm in declared_names(text, start):
                    exports.append((nm, nm))
            pos = start
        out.append(text[pos:])
        text = "".join(out)
        if re.search(r'^[ \t]*(export|import)\b', text, re.M):
            bad = re.search(r'^[ \t]*(export|import)\b.*$', text, re.M).group(0)
            raise LinkError(f"{os.path.relpath(path, HERE)}: cannot link {bad.strip()!r}")
        exported[path] = exports
        ret = ", ".join(f"{name}: {expr}" if name != expr else name for expr, name in exports)
        blocks.append(f"// ---- {os.path.relpath(path, os.path.join(HERE, '..'))}\n"
                      f"const {var[path]} = (() => {{\n" + "\n".join(head) + "\n" + text.rstrip() +
                      f"\nreturn {{ {ret} }};\n}})();")
    return "\n\n".join(blocks), var[entry]


def build():
    js, entry_var = link(ENTRY)
    js += f'\n\n{entry_var}.mount(document.getElementById("gl1seq-studio"));\n'
    if "</script" in js.lower():
        raise LinkError("the linked script contains </script>")
    # a literal U+FFFD reads as a lost character to tools that check pages; in a string it is the same as its escape
    js = js.replace("�", "\\uFFFD")
    with open(os.path.join(SRC, "app.css"), encoding="utf-8") as f:
        css = f.read()
    body = (f'<div id="gl1seq-studio"><p style="padding:24px">Loading gl1-seq Studio…</p></div>\n'
            f'<script type="module">\n{js}</script>\n')
    head = (f"<title>{TITLE}</title>\n"
            f'<meta name="description" content="Compute, version and prove gl1-seq sequence identifiers in the browser.">\n'
            f'<link rel="stylesheet" href="{FONTS}">\n<style>\n{css}</style>\n')
    os.makedirs(DIST, exist_ok=True)
    full = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
            f'{head}</head>\n<body>\n{body}</body>\n</html>\n')
    frag = f'<meta name="claude:viewport-fit-sides" content="cover">\n{head}{body}'
    for name, content in (("gl1seq-studio.html", full), ("gl1seq-studio.artifact.html", frag)):
        with open(os.path.join(DIST, name), "w", encoding="utf-8") as f:
            f.write(content)
        print(f"wrote ui/dist/{name} ({len(content.encode()):,} bytes)")


if __name__ == "__main__":
    try:
        build()
    except LinkError as e:
        sys.exit(f"build failed: {e}")
