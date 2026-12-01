#!/usr/bin/env python
"""
Check that references.bib and the citations in the main text agree.

Detects two failures:
  - orphan entries, present in the .bib but never cited
  - citations without an entry, which bibtex reports but are easy to miss

It also requires every entry to carry a DOI. What it cannot detect is an entry
that exists but has a wrong author list: the key still resolves, so bibtex does
not notice either. The entries were checked
against Crossref for title, first author, year and number of authors.

Usage:
    python scripts/check_bibliography.py
"""

import io
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BIB = ROOT / "paper" / "latex" / "references.bib"
TEX = ROOT / "paper" / "latex" / "01_Article_MainText.tex"

bib = io.open(BIB, encoding="utf-8").read()
tex = io.open(TEX, encoding="utf-8").read()

# Only printed text counts, so LaTeX comments are dropped.
body = "\n".join(re.sub(r"(?<!\\)%.*$", "", line) for line in tex.splitlines())

keys = set(re.findall(r"@\w+\{([^,]+),", bib))
cited = set()
for group in re.findall(r"\\cite[tp]?\{([^}]+)\}", body):
    cited.update(k.strip() for k in group.split(","))

orphans = sorted(keys - cited)
missing = sorted(cited - keys)

print(f"entries in references.bib : {len(keys)}")
print(f"keys cited in the text    : {len(cited)}")
print(f"[{'OK ' if not orphans else 'FAIL'}] orphan entries         : {len(orphans)} {orphans if orphans else ''}")
print(f"[{'OK ' if not missing else 'FAIL'}] citations without entry: {len(missing)} {missing if missing else ''}")

# Every entry must carry a DOI, which is what allows checking it against Crossref.
no_doi = []
for block in re.split(r"\n@", bib):
    m = re.match(r"\w+\{([^,]+),", block if block.startswith("@") is False else block[1:])
    if not m:
        continue
    if "doi" not in block.lower():
        no_doi.append(m.group(1))
print(f"[{'OK ' if not no_doi else 'FAIL'}] entries without DOI    : {len(no_doi)} {no_doi if no_doi else ''}")

if orphans or missing or no_doi:
    sys.exit("INCONSISTENT BIBLIOGRAPHY")
print("\nBibliography consistent.")
