#!/usr/bin/env python3
"""
bipartiteness_lower_bounds.py -- lower bounds on the number of incompatible pairs that must be
deleted to make each incompatibility graph I bipartite, set against the upper bounds in
data/structural_bipartiteness.csv. Where the two meet, the minimum is exact.

Every odd cycle of I must lose at least one edge before I can be bipartite, and edge-disjoint odd
cycles need distinct deletions. A packing of k edge-disjoint odd cycles therefore proves that at
least k edges must be deleted, so the edge-bipartiteness index (edges to delete / |E(I)|) is at
least k / |E(I)|. Triangles are the shortest odd cycles, so a triangle packing is the special case.

The packing is built deterministically. For each of 2,000 seeded shuffles of the sorted triangle
list (seeds 0-1999), edge-disjoint triangles are packed greedily, and shortest odd cycles among the
incompatible pairs not yet used are then added one at a time until none is left (breadth-first
search from every component in sorted order; an edge joining two components at the same depth
closes an odd cycle through their deepest common ancestor). The largest packing is kept. The search
stops early once a packing reaches the upper bound, which no packing can exceed.

data/structural_bipartiteness_packings.csv records packings found by integer programming (option
--milp, which needs SciPy: the largest packing of edge-disjoint odd cycles of length at most 5, or
7 if that falls short of the upper bound). A recorded packing is checked here (each cycle odd,
closed and made of incompatible pairs, no pair used twice) and is used when it is larger than the
packing found by the search. The file records the aqueous relation, where the search falls short.

Usage:  python3 bipartiteness_lower_bounds.py [--emit PATH] [--milp RELATION ...]
The default run uses the relation loaders of motif_statistics.py and the Python standard library.
"""
import argparse
import collections
import csv
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import motif_statistics as M  # noqa: E402

UPPER = os.path.join(HERE, "..", "data", "structural_bipartiteness.csv")
PACKINGS = os.path.join(HERE, "..", "data", "structural_bipartiteness_packings.csv")


def adjacency(edges):
    adj = collections.defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    return adj


def key(a, b):
    return (a, b) if a <= b else (b, a)


def cycle_edges(cyc):
    return [key(cyc[i], cyc[(i + 1) % len(cyc)]) for i in range(len(cyc))]


def triangle_list(edges):
    adj = adjacency(edges)
    out = []
    for v in sorted(adj):
        nb = sorted(u for u in adj[v] if u > v)
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                if nb[j] in adj[nb[i]]:
                    out.append((v, nb[i], nb[j]))
    return out


def greedy_triangles(tris, seed):
    order = sorted(tris)
    random.Random(seed).shuffle(order)
    used, chosen = set(), []
    for t in order:
        es = set(cycle_edges(t))
        if not es & used:
            used |= es
            chosen.append(t)
    return chosen


def shortest_odd_cycle(adj):
    best = None
    for s in sorted(adj):
        dist, par, queue = {s: 0}, {s: None}, [s]
        for u in queue:
            for w in sorted(adj[u]):
                if w not in dist:
                    dist[w], par[w] = dist[u] + 1, u
                    queue.append(w)
        for u in sorted(dist):
            for v in sorted(adj[u]):
                if u < v and dist.get(v) == dist[u]:
                    pu, pv = [u], [v]
                    while par[pu[-1]] is not None:
                        pu.append(par[pu[-1]])
                    while par[pv[-1]] is not None:
                        pv.append(par[pv[-1]])
                    pu.reverse()
                    pv.reverse()
                    k = 0
                    while k < len(pu) and k < len(pv) and pu[k] == pv[k]:
                        k += 1
                    cyc = pu[k - 1:] + pv[k:][::-1]
                    if best is None or len(cyc) < len(best):
                        best = cyc
        if best is not None and len(best) == 3:
            break
    return best


def extend_with_odd_cycles(edges, packing):
    used = {e for c in packing for e in cycle_edges(c)}
    out = list(packing)
    while True:
        cyc = shortest_odd_cycle(adjacency([e for e in edges if key(*e) not in used]))
        if cyc is None:
            return out
        out.append(tuple(cyc))
        used |= set(cycle_edges(cyc))


def search_packing(edges, tris, target=None, seeds=range(2000)):
    """Largest packing found over the seeds (stopping at the target), and the largest triangle
    packing over all seeds."""
    most_tris = max((len(greedy_triangles(tris, sd)) for sd in seeds), default=0)
    best = []
    for seed in seeds:
        tp = greedy_triangles(tris, seed)
        pk = tp if target is not None and len(tp) >= target else extend_with_odd_cycles(edges, tp)
        if len(pk) > len(best):
            best = pk
        if target is not None and len(best) >= target:
            break
    return best, most_tris


def check_packing(edges, packing):
    """True if every cycle is odd, closed and made of incompatible pairs, and no pair repeats."""
    E = {key(*e) for e in edges}
    seen = set()
    for c in packing:
        if len(c) < 3 or len(c) % 2 == 0:
            return False
        for e in cycle_edges(c):
            if e not in E or e in seen:
                return False
            seen.add(e)
    return True


def read_recorded():
    rec = collections.defaultdict(list)
    if os.path.exists(PACKINGS):
        for r in csv.DictReader(open(PACKINGS, encoding="utf-8")):
            rec[r["relation"]].append(tuple(r["components"].split(" ")))
    return rec


def odd_cycles(edges, maxlen):
    adj = adjacency(edges)
    out = set()
    for s in sorted(adj):
        stack = [(s, (s,))]
        while stack:
            u, p = stack.pop()
            for w in adj[u]:
                if w == s and len(p) >= 3 and len(p) % 2 == 1 and p[1] < p[-1]:
                    out.add(p)
                elif w > s and w not in p and len(p) < maxlen:
                    stack.append((w, p + (w,)))
    return sorted(out, key=lambda c: (len(c), c))


def milp_packing(edges, maxlen):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    cyc = odd_cycles(edges, maxlen)
    E = sorted({key(*e) for e in edges})
    idx = {e: i for i, e in enumerate(E)}
    A = np.zeros((len(E), len(cyc)))
    for j, c in enumerate(cyc):
        for e in cycle_edges(c):
            A[idx[e], j] = 1
    res = milp(-np.ones(len(cyc)), constraints=LinearConstraint(A, 0, 1),
               integrality=np.ones(len(cyc)), bounds=Bounds(0, 1))
    if res.x is None:
        raise SystemExit(f"integer program failed: {res.message}")
    return [c for c, x in zip(cyc, res.x) if x > 0.5]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emit", help="write the table as CSV to this path")
    ap.add_argument("--milp", nargs="+", metavar="RELATION",
                    help="find the largest packing of short odd cycles for these relations by "
                         "integer programming (needs SciPy) and record it in "
                         "data/structural_bipartiteness_packings.csv")
    a = ap.parse_args()
    upper = {}
    if os.path.exists(UPPER):
        for r in csv.DictReader(open(UPPER, encoding="utf-8")):
            upper[r["relation"]] = r
    rels = M.relations()
    recorded = read_recorded()
    if a.milp:
        for name in a.milp:
            if name not in rels:
                raise SystemExit(f"unknown relation: {name}")
            ub = upper.get(name, {}).get("edges_to_delete_for_bipartite", "")
            best = milp_packing(rels[name][2], 5)
            if ub and len(best) < int(ub):
                best = milp_packing(rels[name][2], 7)
            recorded[name] = best
            print(f"{name}: integer programming packs {len(best)} edge-disjoint odd cycles")
        with open(PACKINGS, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["relation", "cycle", "length", "components"])
            for name in sorted(recorded):
                for i, c in enumerate(recorded[name], 1):
                    w.writerow([name, i, len(c), " ".join(c)])
    rows = []
    print(f"{'relation':32s}{'|E(I)|':>8s}{'triangles':>10s}{'packed':>8s}{'search':>8s}{'packing':>9s}"
          f"{'lower index':>13s}{'upper index':>13s}{'status':>14s}")
    for name, (n, G, I) in rels.items():
        tris = triangle_list(I)
        up = upper.get(name, {})
        up_idx = up.get("edge_bipartiteness_index", "")
        up_del = up.get("edges_to_delete_for_bipartite", "")
        target = int(up_del) if up_del else None
        source = "search"
        if name in recorded:
            if not check_packing(I, recorded[name]):
                raise SystemExit(f"recorded packing for {name} is not a packing of odd cycles of I")
        pk, most_tris = search_packing(I, tris, target)
        assert check_packing(I, pk), name
        found = len(pk)
        if len(recorded.get(name, [])) > len(pk):
            pk, source = recorded[name], "recorded"
        k, e = len(pk), len(I)
        status = "exact(lb=ub)" if up_del and int(up_del) == k else "interval"
        rows.append(dict(relation=name, edges_I=e, triangles=len(tris), triangle_packing=most_tris,
                         search_packing=found, packing=k, lower_index=f"{k / e:.4f}",
                         upper_index=up_idx,
                         status=status, packing_source=source))
        print(f"{name:32s}{e:>8d}{len(tris):>10d}{most_tris:>8d}{found:>8d}{k:>9d}{k / e:>13.4f}"
              f"{(up_idx or '-'):>13s}{status:>14s}")
    print("\n  packed  = most edge-disjoint triangles found by the seeded greedy search")
    print("  search  = edge-disjoint odd cycles found by the search (triangles, then shortest odd")
    print("            cycles in the rest)")
    print("  packing = the lower bound: the search, or the checked recorded packing when larger")
    if a.emit:
        with open(a.emit, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
