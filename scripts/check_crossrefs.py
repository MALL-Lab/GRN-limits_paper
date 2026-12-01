#!/usr/bin/env python
"""
Check the cross-references of the manuscript.

Detects three things that LaTeX does not report, or reports in a way that is
easy to miss:
  1. Adjacent duplicate references such as "(Figure 1 and Figure 1)", which
     appear when one reference is replaced by another and the result is not
     reread.
  2. References to labels that do not exist.
  3. Labels that are defined but never referenced.

Usage:
    python scripts/check_crossrefs.py
"""

import io
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FILES = [
    ROOT / "paper" / "latex" / "01_Article_MainText.tex",
    ROOT / "paper" / "latex" / "02_Article_Supplementary.tex",
]

body = ""
for f in FILES:
    if f.exists():
        raw = io.open(f, encoding="utf-8").read()
        body += "\n".join(re.sub(r"(?<!\\)%.*$", "", ln) for ln in raw.splitlines()) + "\n"

labels = set(re.findall(r"\\label\{([^}]+)\}", body))
refs = set(re.findall(r"\\ref\{([^}]+)\}", body))

flat = re.sub(r"\s+", " ", body)
dupes = re.findall(r"\\ref\{([^}]+)\}[^.]{0,25}?\\ref\{\1\}", flat)

missing = sorted(refs - labels)
unused = sorted(labels - refs)
# Section labels exist for navigation and are not referenced in the text.
unused = [u for u in unused if not u.startswith("s:")]

print(f"labels defined : {len(labels)}")
print(f"labels cited   : {len(refs)}")
print(f"[{'OK ' if not dupes else 'FAIL'}] adjacent duplicate references: {len(dupes)} {dupes if dupes else ''}")
print(f"[{'OK ' if not missing else 'FAIL'}] refs without a defined label : {len(missing)} {missing if missing else ''}")
print(f"[{'OK ' if not unused else 'WARN'}] labels never referenced      : {len(unused)} {unused if unused else ''}")

if dupes or missing:
    sys.exit("INCONSISTENT CROSS-REFERENCES")
