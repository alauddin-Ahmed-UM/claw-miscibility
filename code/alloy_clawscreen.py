#!/usr/bin/env python3
"""
alloy_clawscreen.py -- induced-claw (K1,3) screen of the binary-alloy relation.

Vertices are elements; edges are miscible pairs. A certified claw excludes every fixed-threshold scalar rule |f(A) - f(B)| <= tau (README.md, Overview).

Input : alloy_miscibility_provenance.csv (pair list with provenance tiers)
Output: claw counts at each provenance tier, and a robustness table.

Usage : python3 alloy_clawscreen.py
"""
import csv
import sys, itertools, sys

TM = {"Zr","Hf","Ti","Nb","Ta","V","Mo","W","Cr","Tc","Re","Mn","Fe","Os","Ru",
      "Co","Ir","Rh","Ni","Pt","Pd","Au","Ag","Cu","Hg","Cd","Zn"}

def load(path):
    rows = list(csv.DictReader(open(path)))
    edge = {frozenset([r['elem_a'], r['elem_b']]): int(r['miscible']) for r in rows}
    tier = {frozenset([r['elem_a'], r['elem_b']]): r['provenance_tier'] for r in rows}
    elements = sorted(set([r['elem_a'] for r in rows] + [r['elem_b'] for r in rows]))
    return edge, tier, elements

def find_claws(edge, elements, restrict=None):
    """Induced claw: hub miscible with a,b,c; a,b,c pairwise immiscible.
       All six pairs must be classified (present in `edge`)."""
    def E(x, y): return edge.get(frozenset([x, y]))
    verts = [e for e in elements if (restrict is None or e in restrict)]
    claws = []
    for hub in verts:
        nbrs = [x for x in verts if x != hub and E(hub, x) == 1]
        for a, b, c in itertools.combinations(nbrs, 3):
            if E(a, b) == 0 and E(a, c) == 0 and E(b, c) == 0:
                claws.append((hub, a, b, c))
    return claws

def triples(claws):
    return set(frozenset([a, b, c]) for _, a, b, c in claws)

def main():
    # Accept the provenance file as an argument, falling back to the historical bare name.
    # Without this the script can only run from a directory that already holds the data file.
    path = sys.argv[1] if len(sys.argv) > 1 else 'alloy_miscibility_provenance.csv'
    edge, tier, elements = load(path)
    keepers = {
        'A_grounded_only':       lambda t: t == 'A_grounded',
        'A+B_incl_outliers':     lambda t: t in ('A_grounded', 'B_outlier_PDvsHTFP', 'B+C_flagged'),
        'A+B+C_all_classified':  lambda t: True,
    }
    print("Provenance-robustness of induced-claw count")
    print("-" * 62)
    for name, keep in keepers.items():
        e = {k: v for k, v in edge.items() if keep(tier[k])}
        c = find_claws(e, elements)
        print(f"  {name:24s}: {len(c):5d} claws / {len(triples(c)):3d} triples / {len(e)} edges")
    # cleanest subspace
    e_tm = {k: v for k, v in edge.items()
            if tier[k] == 'A_grounded' and all(x in TM for x in k)}
    c = find_claws(e_tm, sorted(TM), restrict=TM)
    print(f"  {'TM-TM grounded (clean)':24s}: {len(c):5d} claws / {len(triples(c)):3d} triples / {len(e_tm)} edges")
    print("-" * 62)
    print("Presence of >=1 induced claw at every level => the alloy miscibility")
    print("graph admits no fixed-threshold 1-D descriptor representation.")

if __name__ == "__main__":
    main()
