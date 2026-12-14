"""Largest certified star of each positive relation, with the claw and triangle census
reproduced as a consistency check. Standard library only.

Usage: python3 code/largest_induced_star.py   (runs from any folder)

A certified star K1,n is a hub compatible with n partners whose pairs are all classified
incompatible; unclassified pairs never count as incompatible. For each component h, the
largest such set is found exactly by Bron-Kerbosch clique search in the incompatibility
graph restricted to h's compatible neighbours. Equation 12 of the main text then gives a
lower bound, ceil(log2 n), on the number of criteria of any exact classifier that is a
conjunction of fixed symmetric windows shared by all pairs, and a certified K1,6 excludes
one fixed elliptical distance cutoff shared by all pairs in two dimensions (unit disk
graphs contain no induced K1,6). Both are necessary conditions; neither says that a rule
with that many criteria represents the whole relation.
"""
import csv, math, os
from itertools import combinations

# paths resolve from the package root, so the script runs from any working directory
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')

def census(nodes, comp, inc):
    claws = sum(1 for h in nodes for a, b, c in combinations(sorted(comp[h]), 3)
                if b in inc[a] and c in inc[a] and c in inc[b])
    tri = {tuple(sorted((a, b, c))) for a in nodes for b in inc[a] for c in inc[a] & inc[b]}
    return claws, len(tri)

def max_clique(cands, adj):
    best = []
    def bk(R, P, X):
        nonlocal best
        if not P and not X:
            if len(R) > len(best):
                best = R[:]
            return
        if len(R) + len(P) <= len(best):
            return
        u = max(sorted(P | X), key=lambda v: len(adj[v] & P))
        for v in sorted(P - adj[u]):
            bk(R + [v], P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}
    bk([], set(cands), set())
    return sorted(best)

def star_report(label, nodes, comp, inc, names=None):
    names = names or {v: v for v in nodes}
    claws, tri = census(nodes, comp, inc)
    per_hub = {h: max_clique(comp[h], inc) for h in nodes}
    psi = max(len(s) for s in per_hub.values())
    hubs = sorted(h for h, s in per_hub.items() if len(s) == psi)
    h0 = hubs[0]
    n_stars = sum(1 for h in nodes for c in combinations(sorted(comp[h]), psi)
                  if all(b in inc[a] for a, b in combinations(c, 2)))
    d_min = max(1, math.ceil(math.log2(psi))) if psi >= 1 else 0
    print(f"{label}: claws={claws} triangles={tri} largest_certified_star=K1,{psi} "
          f"hubs_reaching_it={len(hubs)}/{len(nodes)} certified_K1,{psi}_count={n_stars} "
          f"lower_bound_fixed_windows={d_min} excludes_shared_2D_ellipse={psi >= 6}")
    print(f"    example hub: {names[h0]}; leaves: {', '.join(names[x] for x in per_hub[h0])}")
    return psi

def empty(nodes):
    return {v: set() for v in nodes}, {v: set() for v in nodes}

# binary alloys (per-pair provenance list)
rows = list(csv.DictReader(open(os.path.join(D, '01_alloys/alloy_miscibility_provenance.csv'), encoding='utf-8')))
def alloys(keep):
    nodes = sorted({r['elem_a'] for r in rows} | {r['elem_b'] for r in rows})
    comp, inc = empty(nodes)
    for r in rows:
        if keep(r):
            g = comp if r['miscible'] == '1' else inc
            g[r['elem_a']].add(r['elem_b']); g[r['elem_b']].add(r['elem_a'])
    return [v for v in nodes if comp[v] or inc[v]], comp, inc
star_report('Binary alloys, grounded tier', *alloys(lambda r: r['provenance_tier'].startswith('A')))
star_report('Binary alloys, tiers A+B (admitting phase-diagram vs HTFP disagreements)', *alloys(lambda r: r['provenance_tier'] in ('A_grounded', 'B_outlier_PDvsHTFP', 'B+C_flagged')))
star_report('Binary alloys, all classified', *alloys(lambda r: True))
star_report('Binary alloys, TM-TM grounded', *alloys(lambda r: r['provenance_tier'].startswith('A') and r['pair_type'] == 'TM-TM'))

# molecular solvents (symmetric matrix: 1.0 miscible, 0.0 immiscible, blank undetermined)
with open(os.path.join(D, '02_solvents/solvent_miscibility_matrix.csv'), encoding='utf-8') as fh:
    R = list(csv.reader(fh))
names = R[0][1:]
mat = {r[0]: r[1:] for r in R[1:] if r}
comp, inc = empty(names)
for a, b in combinations(range(len(names)), 2):
    x = mat[names[a]][b]
    if x in ('1', '1.0'):
        comp[names[a]].add(names[b]); comp[names[b]].add(names[a])
    elif x in ('0', '0.0'):
        inc[names[a]].add(names[b]); inc[names[b]].add(names[a])
star_report('Molecular solvents', names, comp, inc)

# aqueous multiphase (0 one phase, 2 two phases, 1 gel or precipitate = undetermined)
with open(os.path.join(D, '04_aqueous_multiphase/amps_miscibility_matrix.csv'), encoding='utf-8') as fh:
    R = list(csv.reader(fh))
ids = R[0][1:]
M = {r[0]: r[1:] for r in R[1:] if r}
nm = {r['id']: r['name'] for r in csv.DictReader(open(os.path.join(D, '04_aqueous_multiphase/amps_nodes.csv'), encoding='utf-8'))}
comp, inc = empty(ids)
for a, b in combinations(range(len(ids)), 2):
    codes = {M[ids[a]][b], M[ids[b]][a]}
    if codes == {'0'}:
        comp[ids[a]].add(ids[b]); comp[ids[b]].add(ids[a])
    elif codes == {'2'}:
        inc[ids[a]].add(ids[b]); inc[ids[b]].add(ids[a])
star_report('Aqueous multiphase', ids, comp, inc, nm)

# aqueous cross-check against the source: cliques of mutually immiscible solutes by size.
# Mace et al. (2012) report 247 predicted systems with three or more phases, including
# five six-phase systems.
sizes = {}
six = []
def grow(R, P):
    if len(R) >= 3:
        sizes[len(R)] = sizes.get(len(R), 0) + 1
    if len(R) == 6:
        six.append(R)
    for v in sorted(P, key=int):
        grow(R + [v], {u for u in P if int(u) > int(v)} & inc[v])
grow([], set(ids))
print(f"Aqueous cliques in I by size: {dict(sorted(sizes.items()))}; total size>=3: {sum(sizes.values())}")
for c in six:
    print("    6-clique:", ", ".join(sorted(nm[x] for x in c)))
