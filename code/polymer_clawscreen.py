#!/usr/bin/env python3
"""
polymer_clawscreen.py -- induced-claw (K1,3) screen of the polymer-blend relation.

A certified claw excludes every fixed-threshold scalar rule |f(A) - f(B)| <= tau (README.md, Overview). The input table is not distributed (README.md).

Input : edges_corpus.csv  (columns include polymer_A_pid, polymer_B_pid, label)
Output: printed claw counts under three undetermined-cell policies, and the
        named witness enumeration.

Reads only the corpus edge list. Literature-completed edges (see
witness_provenance.csv) are applied with the --literature flag, which adds the
leaf-leaf immiscibilities from primary sources as a separate layer.
"""
import csv, argparse
from itertools import combinations
from collections import defaultdict


def load_edges(path):
    edges = {}
    names = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh):
            a, b = row['polymer_A_pid'], row['polymer_B_pid']
            names[a] = row['polymer_A_name']
            names[b] = row['polymer_B_name']
            lab = row['label']
            edges[frozenset((a, b))] = None if lab == '' else int(lab)
    return edges, names


# Literature-completed leaf-leaf immiscibilities (primary DSC sources; see
# witness_provenance.csv for citations and methods). Kept separate from corpus.
LITERATURE_IMMISCIBLE = [
    frozenset(('P090089', 'P090175')),  # PCL - PHB : two Tm DSC, homopolymer
    frozenset(('P090176', 'P090175')),  # PLA - PHB : two Tg + double-melting DSC, high-Mw homopolymer
]


def apply_policy(edges, policy, use_literature=False):
    L = {}
    for pair, lab in edges.items():
        if lab is None:
            if use_literature and pair in LITERATURE_IMMISCIBLE:
                L[pair] = 0
            elif policy == 'exclude':
                continue
            elif policy == 'miscible':
                L[pair] = 1
            elif policy == 'immiscible':
                L[pair] = 0
        else:
            L[pair] = lab
    return L


def screen(L):
    """Return list of (hub, (leaf1, leaf2, leaf3)) induced claws."""
    mis = defaultdict(set)
    for pair, lab in L.items():
        if lab == 1:
            a, b = tuple(pair)
            mis[a].add(b); mis[b].add(a)

    def immis(x, y):
        return L.get(frozenset((x, y))) == 0

    claws = []
    for hub in mis:
        leaves = sorted(mis[hub])
        for tri in combinations(leaves, 3):
            if all(immis(x, y) for x, y in combinations(tri, 2)):
                claws.append((hub, tri))
    return claws


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('edges', nargs='?', default='edges_corpus.csv')
    ap.add_argument('--literature', action='store_true',
                    help='inject primary-literature leaf-leaf immiscibilities')
    args = ap.parse_args()

    edges, names = load_edges(args.edges)
    n_nodes = len({p for pair in edges for p in pair})
    print(f'Graph: {n_nodes} nodes, {len(edges)} observed pairs')
    print()

    print('Corpus-only induced-claw counts:')
    for policy in ('exclude', 'miscible', 'immiscible'):
        L = apply_policy(edges, policy, use_literature=False)
        claws = screen(L)
        note = ' (imputation artifacts)' if policy == 'immiscible' and claws else ''
        print(f'  undetermined -> {policy:<10}: {len(claws)} claw(s){note}')
    print()

    print('Literature-completed (corpus hub-edges + primary leaf-leaf immiscibilities):')
    for policy in ('exclude', 'miscible'):
        L = apply_policy(edges, policy, use_literature=True)
        claws = screen(L)
        print(f'  undetermined -> {policy:<10}: {len(claws)} claw(s)')
        for hub, tri in claws:
            hn = names.get(hub, hub)
            ln = ', '.join(names.get(x, x) for x in tri)
            print(f'      hub={hn} | leaves={{{ln}}}')


if __name__ == '__main__':
    main()
