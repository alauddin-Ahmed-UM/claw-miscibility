#!/usr/bin/env python3
"""
motif_statistics.py -- triangle and claw statistics for all five relations, reported against
two denominators.

Triangle density is usually written as triangles in I divided by C(n,3). That denominator counts
every triple of components, including triples in which one or more pairs were never measured. It
therefore charges a relation for triples it had no opportunity to close, and a sparsely measured
relation can look triangle-poor because it is under-observed.

Coverage here ranges from 98% of all possible pairs (solvents) to 0.9% (ionic liquids), a
difference of two orders of magnitude, so the global density is not comparable across these
relations. The observation-adjusted density divides instead by the number of triples in which all
three pairs are classified, which is the number of triples that could have closed.

The two denominators also reorder the relations. On the global denominator the polymer corpus is
among the most triangle-poor; on the adjusted denominator it is the most triangle-rich of the five.
The reordering reflects coverage, not chemistry, and both densities are reported.

The claw result itself is unaffected: claw and triangle counts are enumerated directly from the
classified pairs and do not depend on either denominator.
"""
import collections
import csv
import os
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "data")


def triangles(edges):
    adj = collections.defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    t = 0
    for v in sorted(adj):
        nb = [u for u in adj[v] if u > v]
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                if nb[j] in adj[nb[i]]:
                    t += 1
    return t


def from_matrix(path, miscible, immiscible):
    rows = list(csv.reader(open(path)))
    hdr = [h.strip() for h in rows[0][1:]]
    G, I = [], []
    for r in rows[1:]:
        a = r[0].strip()
        for k, v in enumerate(r[1:]):
            b, v = hdr[k], v.strip()
            if a == b or not v or a > b:
                continue
            if v in miscible:
                G.append((a, b))
            elif v in immiscible:
                I.append((a, b))
    return G, I, len(set(hdr))


def from_edges(path, ca, cb, col, miscible, immiscible, keep=None):
    G, I, N = [], [], set()
    for r in csv.DictReader(open(path)):
        if keep and not keep(r):
            continue
        a, b = r[ca].strip(), r[cb].strip()
        N |= {a, b}
        v = r[col].strip().lower()
        if v in miscible:
            G.append((a, b))
        elif v in immiscible:
            I.append((a, b))
    return G, I, len(N)


def relations():
    out = {}
    G, I, n = from_edges(os.path.join(D, "01_alloys", "alloy_miscibility_provenance.csv"),
                         "elem_a", "elem_b", "miscible", {"1"}, {"0"},
                         keep=lambda r: r["provenance_tier"] == "A_grounded")
    out["Binary alloys (grounded tier)"] = (n, G, I)
    G, I, n = from_matrix(os.path.join(D, "02_solvents", "solvent_miscibility_matrix.csv"),
                          {"1.0", "1"}, {"0.0", "0"})
    out["Molecular solvents"] = (n, G, I)
    G, I, n = from_matrix(os.path.join(D, "04_aqueous_multiphase", "amps_miscibility_matrix.csv"),
                          {"0"}, {"2"})
    out["Aqueous multiphase"] = (n, G, I)
    # The polymer and ionic-liquid files are withheld from the public release (upstream terms;
    # see README.md); those two relations are reported only when the files are present.
    p = os.path.join(D, "03_polymer_blends", "edges_corpus.csv")
    if os.path.exists(p):
        G, I, n = from_edges(p, "polymer_A_name", "polymer_B_name", "label_text",
                             {"miscible"}, {"immiscible"})
        out["Polymer blends (corpus)"] = (n, G, I)
    p = os.path.join(D, "05_ionic_liquids", "il_miscibility_provenance.csv")
    if os.path.exists(p):
        G, I, n = from_edges(p, "cmp_a_name", "cmp_b_name", "label_text",
                             {"miscible"}, {"immiscible"})
        out["Ionic liquids"] = (n, G, I)
    return out


def main():
    print(f"{'relation':32s}{'n':>6s}{'|G|':>7s}{'|I|':>7s}{'obs pairs':>10s}"
          f"{'coverage':>10s}{'I-tri':>7s}{'obs triples':>12s}{'global dens':>13s}{'adjusted':>10s}")
    for name, (n, G, I) in relations().items():
        obs = G + I
        ti, to = triangles(I), triangles(obs)
        print(f"{name:32s}{n:>6d}{len(G):>7d}{len(I):>7d}{len(obs):>10d}"
              f"{len(obs) / comb(n, 2):>10.3f}{ti:>7d}{to:>12d}"
              f"{ti / comb(n, 3):>13.2e}{(ti / to if to else 0):>10.4f}")
    print("\n  coverage      = classified pairs / C(n,2)")
    print("  global dens   = triangles in I / C(n,3)            [charges unmeasured triples]")
    print("  adjusted      = triangles in I / fully classified triples")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
