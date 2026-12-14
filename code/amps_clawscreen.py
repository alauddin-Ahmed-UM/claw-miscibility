#!/usr/bin/env python3
"""
amps_clawscreen.py -- induced-claw (K1,3) screen of the aqueous multiphase (AMPS) relation.

A certified claw excludes every fixed-threshold scalar rule |f(A) - f(B)| <= tau (README.md, Overview).

Data: two-component aqueous miscibility screen of 23 polymers + 11 surfactants (561 pairs)
from Mace et al., J. Am. Chem. Soc. 2012, 134, 9094-9097 (DOI 10.1021/ja303183z), Figure 1 /
Table S2. Each pair is labelled miscible (single homogeneous phase), incompatible
(precipitate/gel), or immiscible (aqueous two-phase system).

Edge convention:
  miscible (0)      -> edge
  immiscible (2)    -> non-edge (leaf-leaf immiscibility)
  incompatible (1)  -> undetermined: neither a clean liquid-liquid edge nor a clean
                       liquid-liquid non-edge; handled under three policies below.

Two witness families are reported:
  * POLYMER-HUB claws: hub is one of the 34 components, miscible with three components that
    are pairwise immiscible. No water needed.
  * WATER-HUB claws: every component is water-soluble, so water is a universal miscible hub;
    each immiscible triangle {A,B,C} plus water is an induced claw. The count of immiscible
    triangles equals the number of water-hub claws.

Usage: python3 amps_clawscreen.py [amps_miscibility_provenance.csv]
"""

import csv
import sys
from itertools import combinations
from collections import defaultdict


def load(path):
    mis, imm, inc, names = set(), set(), set(), {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            a, b = int(r["comp_a_id"]), int(r["comp_b_id"])
            names[a] = r["comp_a_name"]; names[b] = r["comp_b_name"]
            lab = int(r["label"])
            e = frozenset((a, b))
            (mis if lab == 0 else inc if lab == 1 else imm).add(e)
    return mis, inc, imm, names


def polymer_hub_claws(mis, imm, names):
    madj = defaultdict(set)
    for e in mis:
        a, b = tuple(e); madj[a].add(b); madj[b].add(a)
    claws = []
    for hub in madj:
        for tri in combinations(sorted(madj[hub]), 3):
            if all(frozenset((x, y)) in imm for x, y in combinations(tri, 2)):
                claws.append((hub, tri))
    return claws


def immiscible_triangles(imm):
    adj = defaultdict(set)
    for e in imm:
        a, b = tuple(e); adj[a].add(b); adj[b].add(a)
    tris = []
    for a in adj:
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[a] & adj[b]:
                if c > b:
                    tris.append((a, b, c))
    return tris


def max_clique(imm):
    adj = defaultdict(set)
    nodes = set()
    for e in imm:
        a, b = tuple(e); adj[a].add(b); adj[b].add(a); nodes |= {a, b}
    best = [0, set()]

    def bk(R, P, X):
        if not P and not X:
            if len(R) > best[0]:
                best[0] = len(R); best[1] = set(R)
            return
        for v in sorted(P):
            bk(R | {v}, P & adj[v], X & adj[v])
            P = P - {v}; X = X | {v}
    bk(set(), set(nodes), set())
    return best


def clique_census(imm):
    """Number of cliques of each size >= 3 in the immiscibility graph (not only maximal ones).

    A k-clique is a set of k components that are pairwise immiscible, i.e. a candidate k-phase
    system. The counts are compared with the predicted three- to six-phase systems listed in the
    source's Supporting Information (Mace et al. 2012, SI Tables S3-S6).
    """
    adj = defaultdict(set)
    for e in imm:
        a, b = tuple(e); adj[a].add(b); adj[b].add(a)
    census, largest = defaultdict(int), []

    def grow(clique, cand):
        if len(clique) >= 3:
            census[len(clique)] += 1
            if not largest or len(clique) > len(largest[0]):
                largest[:] = [tuple(sorted(clique))]
            elif len(clique) == len(largest[0]):
                largest.append(tuple(sorted(clique)))
        for v in sorted(cand):
            grow(clique + [v], {u for u in cand if u > v} & adj[v])

    for v in sorted(adj):
        grow([v], {u for u in adj[v] if u > v})
    return dict(sorted(census.items())), sorted(largest)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "amps_miscibility_provenance.csv"
    mis, inc, imm, names = load(path)
    n = len({p for e in (mis | inc | imm) for p in e})
    print(f"Graph: {n} components, {len(mis)+len(inc)+len(imm)} pairs "
          f"({len(mis)} miscible / {len(inc)} incompatible / {len(imm)} immiscible)")

    print("\nPolymer-hub induced claws (incompatible-cell policy):")
    for name, m2, i2 in (("exclude", mis, imm),
                         ("treat-as-miscible", mis | inc, imm),
                         ("treat-as-immiscible", mis, imm | inc)):
        c = polymer_hub_claws(m2, i2, names)
        hubs = len({x[0] for x in c})
        print(f"  {name:<20}: {len(c)} claw(s) across {hubs} hub(s)")

    claws = polymer_hub_claws(mis, imm, names)
    tris = immiscible_triangles(imm)
    mc = max_clique(imm)
    print(f"\nWater-hub claws (immiscible triangles + universal water hub): {len(tris)}")
    census, largest = clique_census(imm)
    print(f"Max immiscible clique size: {mc[0]} -> "
          f"{sorted(names[i] for i in mc[1])}")
    print(f"Immiscible cliques by size: "
          + " ".join(f"{k}:{v}" for k, v in census.items())
          + f" (total {sum(census.values())}; SI Tables S3-S6 of the source list 122, 87, 33 and 5)")
    print(f"Distinct maximum cliques of size {mc[0]}: {len(largest)}")
    for c in largest:
        print(f"  {sorted(names[i] for i in c)}")

    print("\nExample polymer-hub witness:")
    ex = next(c for c in claws if names[c[0]] == "polyacrylamide"
              and set(names[x] for x in c[1]) == {"Ficoll", "dextran", "hydroxyethyl cellulose"})
    print(f"  hub={names[ex[0]]} | leaves={{{', '.join(names[x] for x in ex[1])}}}")


if __name__ == "__main__":
    main()
