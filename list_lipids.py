#!/usr/bin/env python3
"""
list_lipids.py

Print the lipids that the itp files of a directory define: the name that memble
takes, the chains, and the class. The names are short, and two of them are easily
confused: POP2 is the 3,4-bisphosphate of phosphatidylinositol and POP6 is the
4,5-bisphosphate.

  memble --lipids               every lipid
  memble --lipids PIP2          the lipids whose line holds "PIP2"
  memble --lipids 16:0/18:1 PE  ... and holds "PE" as well
"""

import argparse
import glob
import os
import re
import sys

SKIP = ("solvent", "ions", "hydrocarbon", "ffbonded")
CLASS = (("etherphospholipids", "ether phospholipid"), ("plasmalogens", "plasmalogen"),
         ("BMP", "bis(monoacylglycero)phosphate"), ("_CL_", "cardiolipin"),
         ("_SM_", "sphingomyelin"), ("phosphoinositides", "phosphoinositide"),
         ("phospholipids", "phospholipid"), ("ceramides", "ceramide"),
         ("triglycerides", "triglyceride"), ("diglycerides", "diglyceride"),
         ("monoglycerides", "monoglyceride"), ("fattyacids", "fatty acid"),
         ("sterols", "sterol"), ("DOTAP", "cationic lipid"))


def lipids(directory):
    """-> list of (name, description, class, file), in the order of the files."""
    out = []
    for path in sorted(glob.glob(os.path.join(directory, "*.itp"))):
        base = os.path.basename(path)
        if any(k in base for k in SKIP) or base == "martini_v3.0.0.itp":
            continue
        kind = next((v for k, v in CLASS if k in base), "")
        head = re.search(r"(?:phospholipids|plasmalogens)_(P[A-Z])_", base)
        text, names, sec = {}, [], None
        with open(path, errors="replace") as fh:
            for raw in fh:
                m = re.match(r";+\s*martini lipid topology for (.*?)\s*\((\w+)\)\s*,",
                             raw, re.I)
                if m:
                    text[m[2]] = m[1]
                s = raw.split(";")[0].strip()
                if s.startswith("["):
                    sec = s.strip("[] ").lower()
                elif s and sec == "moleculetype":
                    names.append(s.split()[0])
                    sec = None
        for n in names:
            if n.startswith("INO"):          # a free head group, not a lipid
                continue
            d = text.get(n, "cholesterol" if n == "CHOL" else "")
            if head:                         # "LE" and "EE" are written out as PE
                d = re.sub(r"\b[EL]([ACEGS])$", r"P\1", d)
            out.append((n, d, kind, base))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("words", nargs="*")
    args = ap.parse_args()
    rows = lipids(args.dir)
    if not rows:
        sys.exit("no lipid is defined by the itp files of %s" % args.dir)
    n = 0
    for name, d, kind, base in rows:
        line = "%-10s %-34s %s" % (name, d, kind)
        if all(w.lower() in (line + " " + base).lower() for w in args.words):
            print(line.rstrip())
            n += 1
    print("%d of %d lipids" % (n, len(rows)), file=sys.stderr)


if __name__ == "__main__":
    main()
