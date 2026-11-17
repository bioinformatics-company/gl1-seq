#!/usr/bin/env python3
"""Build the genome browser into one HTML file (no Node, no bundler, no third-party code).

    python3 genome/ui/build.py

Links genome/ui/src/app.mjs and the JavaScript port it imports into one inline module with the
linker of gl1-seq Studio (ui/build.py), and the reconstruction worker (src/worker.mjs) into a second
bundle that the page starts from a string, so the single file works when opened from disk.

Outputs, in genome/ui/dist/:
  gl1seq-genome.html           the complete page (double-click it, or serve it next to packs)
  gl1seq-genome.artifact.html  the same without the document skeleton, for hosts that add one
"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(HERE, "src")
DIST = os.path.join(HERE, "dist")
TITLE = "gl1-seq Genome"


def studio_linker():
    spec = importlib.util.spec_from_file_location("gsq_studio_build", os.path.join(ROOT, "ui", "build.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def build() -> None:
    L = studio_linker()
    app_js, app_var = L.link(os.path.join(SRC, "app.mjs"))
    worker_js, _ = L.link(os.path.join(SRC, "worker.mjs"))
    js = ("globalThis.__GSQ_WORKER__ = " + json.dumps(worker_js) + ";\n\n" + app_js +
          f'\n\n{app_var}.mount(document.getElementById("gsq-genome"));\n')
    if "</script" in js.lower():
        raise L.LinkError("the linked script contains </script>")
    js = js.replace("�", "\\uFFFD")
    with open(os.path.join(SRC, "app.css"), encoding="utf-8") as f:
        css = f.read()
    body = (f'<div id="gsq-genome"><p style="padding:24px;font-family:system-ui,sans-serif">Loading {TITLE}…</p></div>\n'
            f'<script type="module">\n{js}</script>\n')
    head = (f"<title>{TITLE}</title>\n"
            '<meta name="description" content="Browse a reference genome and public genomes read from chain state, '
            'compare them, and rebuild any haplotype against its recorded gl1-seq id.">\n'
            f"<style>\n{css}</style>\n")
    full = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
            f"{head}</head>\n<body>\n{body}</body>\n</html>\n")
    frag = f'<meta name="claude:viewport-fit-sides" content="cover">\n{head}{body}'
    os.makedirs(DIST, exist_ok=True)
    for name, content in (("gl1seq-genome.html", full), ("gl1seq-genome.artifact.html", frag)):
        with open(os.path.join(DIST, name), "w", encoding="utf-8") as f:
            f.write(content)
        print(f"wrote genome/ui/dist/{name} ({len(content.encode()):,} bytes)")


if __name__ == "__main__":
    try:
        build()
    except Exception as e:  # LinkError and the like
        sys.exit(f"build failed: {e}")
