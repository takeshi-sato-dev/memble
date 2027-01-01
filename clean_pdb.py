#!/usr/bin/env python3
"""
clean_pdb.py

Take a structure as the Protein Data Bank distributes it and keep the protein.

An entry of a membrane protein usually holds more than the protein: ligands,
detergents, bound lipids, sugars, ions, water, a second copy of the molecule,
several models, or two alternate positions of one side chain. martinize2 reads
amino acids, and memble builds one chain, so each of these is dealt with here
and everything that was removed is reported.

  * residues that are not amino acids are removed
  * selenomethionine becomes methionine
  * of several models, the first is kept
  * of alternate positions, the one with the highest occupancy is kept
  * --chain keeps one chain; a file with several protein chains and no --chain
    is refused, because memble cannot know which one is meant

A file that needs none of this is copied unchanged.

Exit status: 0 done, 3 several chains and no --chain, 4 no such chain or no
protein in the file.
"""

import argparse
import shutil
import sys
from collections import Counter, OrderedDict

AMINO = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
            "THR TRP TYR VAL HSD HSE HSP HID HIE HIP CYX CYM ASH GLH LYN".split())


def read(path):
    """The atom lines of the first model, and whether others were dropped."""
    lines, models = [], 0
    for ln in open(path, errors="replace"):
        if ln.startswith("MODEL"):
            models += 1
        if models > 1:
            continue
        if ln.startswith(("ATOM", "HETATM")):
            lines.append(ln)
    return lines, models


def clean(lines, chain=""):
    """-> (kept lines, report). The report names all that was changed."""
    rep = {"removed": Counter(), "mse": 0, "altloc": 0, "kept_modified": Counter(),
           "chains": [], "gaps": []}
    groups = OrderedDict()
    for ln in lines:
        groups.setdefault((ln[21], ln[22:27], ln[17:20].strip()), []).append(ln)
    out = []
    for (ch, num, res), atoms in groups.items():
        names = {a[12:16].strip() for a in atoms}
        if res == "MSE":
            rep["mse"] += 1
            atoms = ["ATOM  " + a[6:12] + (" SD " if a[12:16].strip() == "SE" else a[12:16])
                     + a[16] + "MET" + a[20:76].ljust(56)
                     + (" S" if a[12:16].strip() == "SE" else a[76:78].rjust(2))
                     + "\n" for a in atoms]
        elif res not in AMINO:
            if not {"N", "CA", "C"} <= names:
                rep["removed"][res] += 1
                continue
            rep["kept_modified"][res] += 1    # part of the chain; martinize2 decides
        if any(a[16] != " " for a in atoms):
            best = {}
            for a in atoms:
                try:
                    occ = float(a[54:60])
                except ValueError:
                    occ = 1.0
                k = a[12:16]
                if k not in best or occ > best[k][0]:
                    best[k] = (occ, a)
            if len(best) < len(atoms):
                rep["altloc"] += 1
            atoms = [v[1][:16] + " " + v[1][17:] for v in best.values()]
        out.append((ch, num, atoms))
    rep["chains"] = list(OrderedDict.fromkeys(ch for ch, _, _ in out))
    if chain:
        out = [g for g in out if g[0] == chain]
    last = None
    for ch, num, atoms in out:
        try:
            n = int(num[:4])
        except ValueError:
            continue
        if last and last[0] == ch and n > last[1] + 1:
            rep["gaps"].append("%s%d-%d" % (ch.strip(), last[1] + 1, n - 1))
        last = (ch, n)
    return [a for _, _, atoms in out for a in atoms], rep


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chain", default="")
    ap.add_argument("--keep-all-chains", action="store_true")
    args = ap.parse_args()

    lines, models = read(args.inp)
    kept, rep = clean(lines, args.chain)
    if not rep["chains"]:
        print("no amino acid residue was found in %s" % args.inp)
        sys.exit(4)
    names = ", ".join(c if c.strip() else "(blank)" for c in rep["chains"])
    if args.chain and args.chain not in rep["chains"]:
        print("chain %s is not in the file; the protein chains are %s"
              % (args.chain, names))
        sys.exit(4)
    if len(rep["chains"]) > 1 and not args.chain and not args.keep_all_chains:
        print("the file holds %d protein chains: %s" % (len(rep["chains"]), names))
        sys.exit(3)

    if models > 1:
        print("  the first of %d models was kept" % models)
    if rep["removed"]:
        print("  removed, because they are not amino acids: "
              + ", ".join("%s (%d)" % kv for kv in rep["removed"].most_common()))
    if args.chain and len(rep["chains"]) > 1:
        print("  chain %s was kept; the file also holds %s" % (args.chain, ", ".join(
            c if c.strip() else "(blank)" for c in rep["chains"] if c != args.chain)))
    if rep["mse"]:
        print("  %d selenomethionine residues were changed to methionine" % rep["mse"])
    if rep["altloc"]:
        print("  one position was kept for %d residues with alternate positions"
              % rep["altloc"])
    if rep["kept_modified"]:
        print("  modified residues were kept: "
              + ", ".join("%s (%d)" % kv for kv in rep["kept_modified"].most_common()))
    if rep["gaps"]:
        print("  NOTE: residues that the structure does not show: "
              + ", ".join(rep["gaps"]))
        print("        the chain is broken there; model them before the build if"
              " they matter")
    if kept == lines and models <= 1:
        if args.inp != args.out:
            shutil.copyfile(args.inp, args.out)
        return
    with open(args.out, "w") as fh:
        prev = None
        for a in kept:
            if prev is not None and a[21] != prev:
                fh.write("TER\n")
            prev = a[21]
            fh.write(a if a.endswith("\n") else a + "\n")
        fh.write("TER\nEND\n")


if __name__ == "__main__":
    main()
