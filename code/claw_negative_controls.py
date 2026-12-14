"""Induced-claw enumeration on small reference graphs (negative and positive controls).
An independent implementation of the counting rule, cross-checked against the production readers
and enumerators. For each graph: number of induced claws K1,3, and whether the
graph is a unit interval graph (checked by brute force over vertex orderings with the
umbrella property: for i<j<k, v_i~v_k implies v_i~v_j and v_j~v_k; Looges and Olariu 1993)."""
from itertools import combinations, permutations

def graph(n, edges):
    adj = {v: set() for v in range(n)}
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    return adj

def claws(adj):
    # every pair is classified (complete relation): non-edges are incompatible
    c = 0
    for h in adj:
        for a, b, d in combinations(sorted(adj[h]), 3):
            if b not in adj[a] and d not in adj[a] and d not in adj[b]:
                c += 1
    return c

def unit_interval(adj):
    V = list(adj)
    for order in permutations(V):
        ok = True
        for i, j, k in combinations(range(len(V)), 3):
            vi, vj, vk = order[i], order[j], order[k]
            if vk in adj[vi] and not (vj in adj[vi] and vk in adj[vj]):
                ok = False; break
        if ok:
            return True
    return False

cyc = lambda n: [(i, (i + 1) % n) for i in range(n)]
G = {
    'claw K1,3 (positive control)': graph(4, [(0, 1), (0, 2), (0, 3)]),
    'star K1,4 (positive control)': graph(5, [(0, 1), (0, 2), (0, 3), (0, 4)]),
    'C4 (4-cycle)': graph(4, cyc(4)),
    'C5 (5-cycle)': graph(5, cyc(5)),
    'C4 with a true twin of one vertex': graph(5, cyc(4) + [(4, 0), (4, 1), (4, 3)]),
    'C5 with a true twin of one vertex': graph(6, cyc(5) + [(5, 0), (5, 1), (5, 4)]),
    'K5 - e': graph(5, [e for e in combinations(range(5), 2) if e != (0, 1)]),
    'net (triangle with three pendants)': graph(6, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 4), (2, 5)]),
    'tent (3-sun)': graph(6, [(0, 1), (1, 2), (0, 2), (3, 0), (3, 1), (4, 1), (4, 2), (5, 0), (5, 2)]),
    'paw (claw plus one leaf-leaf edge)': graph(4, [(0, 1), (0, 2), (0, 3), (1, 2)]),
}
# expected (induced claws, unit interval) for each graph; the run stops on any mismatch
EXPECT = {
    'claw K1,3 (positive control)': (1, False),
    'star K1,4 (positive control)': (4, False),
    'C4 (4-cycle)': (0, False),
    'C5 (5-cycle)': (0, False),
    'C4 with a true twin of one vertex': (0, False),
    'C5 with a true twin of one vertex': (0, False),
    'K5 - e': (0, True),
    'net (triangle with three pendants)': (0, False),
    'tent (3-sun)': (0, False),
    'paw (claw plus one leaf-leaf edge)': (0, True),
}
print(f"{'graph':40s} {'induced claws':>14s} {'unit interval':>14s}")
for name, adj in G.items():
    got = (claws(adj), unit_interval(adj))
    assert got == EXPECT[name], (name, got, EXPECT[name])
    print(f"{name:40s} {got[0]:14d} {str(got[1]):>14s}")

# explicit fixed-threshold representation of K5 - e (vertices 0 and 1 non-adjacent), tau = 1
f = {0: 0.0, 1: 1.5, 2: 0.75, 3: 0.75, 4: 0.75}
adj = G['K5 - e']
assert all((abs(f[u] - f[v]) <= 1.0) == (v in adj[u]) for u, v in combinations(range(5), 2))
print('K5 - e reproduced by f =', f, 'with tau = 1')
# explicit fixed-threshold representation of the paw (hub 0; leaves 1, 2 adjacent; leaf 3), tau = 1
f = {0: 1.0, 1: 1.8, 2: 1.8, 3: 0.0}
adj = G['paw (claw plus one leaf-leaf edge)']
assert all((abs(f[u] - f[v]) <= 1.0) == (v in adj[u]) for u, v in combinations(range(4), 2))
print('paw reproduced by f =', f, 'with tau = 1')
print('all 10 reference graphs match the expected values')

# ---- the same graphs through the production readers and enumerators -------------------------
# The count above comes from an independent implementation of the enumeration rule. Here every
# graph is written to the two deposited CSV layouts and read back by the production code:
# the solvent matrix reader (rows in column order and rows permuted), the alloy pair-list reader,
# the aqueous enumerator, and the figure counter. Extra fixtures: an unclassified leaf pair must
# give no claw; a four-leaf star with one compatible leaf pair has two claws; a matrix whose row
# labels do not match its column labels must be rejected.
import csv, os, random, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import solvent_clawscreen as SC
import alloy_clawscreen as AC
import amps_clawscreen as MC
import make_figures as MF


def production_counts(n, comp, inc, tmp, tag):
    """comp, inc: sets of frozenset pairs; pairs in neither are unclassified."""
    names = [f"v{i}" for i in range(n)]
    def lab(i, j):
        e = frozenset((i, j))
        return "1.0" if e in comp else "0.0" if e in inc else ""
    out = {}
    for order_tag, order in (("matrix", list(range(n))),
                             ("matrix, rows permuted", random.Random(n).sample(range(n), n))):
        fp = os.path.join(tmp, f"{tag}_m.csv")
        with open(fp, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow([""] + names)
            for i in order:
                w.writerow([names[i]] + ["" if i == j else lab(i, j) for j in range(n)])
        out[order_tag] = SC.MiscibilityGraph.from_csv(fp).find_claws().n_claws
    fp = os.path.join(tmp, f"{tag}_a.csv")
    with open(fp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["elem_a", "elem_b", "miscible", "provenance_tier"])
        for i, j in combinations(range(n), 2):
            if lab(i, j):
                w.writerow([names[i], names[j], int(float(lab(i, j))), "A_grounded"])
    edge, _, elements = AC.load(fp)
    out["alloy pair list"] = len(AC.find_claws(edge, elements))
    fp = os.path.join(tmp, f"{tag}_q.csv")
    with open(fp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["comp_a_id", "comp_b_id", "comp_a_name", "comp_b_name", "label"])
        for i, j in combinations(range(n), 2):
            e = frozenset((i, j))
            w.writerow([i, j, names[i], names[j], 0 if e in comp else 2 if e in inc else 1])
    mis, _, imm, nm = MC.load(fp)
    out["aqueous enumerator"] = len(MC.polymer_hub_claws(mis, imm, nm))
    out["figure counter"] = MF.count_claws(comp, inc)
    return out


def complete(adj):
    comp = {frozenset((u, v)) for u in adj for v in adj[u]}
    allp = {frozenset(p) for p in combinations(sorted(adj), 2)}
    return comp, allp - comp


with tempfile.TemporaryDirectory() as tmp:
    for k, (name, adj) in enumerate(G.items()):
        comp, inc = complete(adj)
        got = production_counts(len(adj), comp, inc, tmp, f"g{k}")
        assert set(got.values()) == {EXPECT[name][0]}, (name, got)
    claw = G['claw K1,3 (positive control)']
    comp, inc = complete(claw)
    got = production_counts(4, comp, inc - {frozenset((1, 2))}, tmp, "unk")
    assert set(got.values()) == {0}, ("unclassified leaf pair", got)
    star = graph(5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2)])
    comp, inc = complete(star)
    got = production_counts(5, comp, inc, tmp, "star")
    assert set(got.values()) == {2}, ("four-leaf star with one compatible leaf pair", got)
    fp = os.path.join(tmp, "bad.csv")
    with open(fp, "w", newline="") as f:
        csv.writer(f).writerows([["", "v0", "v1"], ["v0", "", "1.0"], ["v2", "1.0", ""]])
    try:
        SC.MiscibilityGraph.from_csv(fp)
        raise AssertionError("mismatched row labels were accepted")
    except ValueError:
        pass
    fp = os.path.join(tmp, "dup.csv")
    with open(fp, "w", newline="") as f:
        csv.writer(f).writerows([["", "a", "a"], ["a", "", "1.0"], ["a", "1.0", ""]])
    try:
        SC.MiscibilityGraph.from_csv(fp)
        raise AssertionError("matching duplicate labels were accepted")
    except ValueError:
        pass
print("production routines agree on all 10 graphs: solvent matrix reader (column order and "
      "permuted rows), alloy pair-list reader, aqueous enumerator, figure counter")
print("unclassified leaf pair: 0 claws; four-leaf star with one compatible leaf pair: 2 claws; "
      "mismatched row labels rejected; duplicate labels rejected")
