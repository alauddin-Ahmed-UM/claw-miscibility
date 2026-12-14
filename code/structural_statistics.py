#!/usr/bin/env python3
"""
structural_statistics.py -- three structural calculations reported in the manuscript.

1. Degree-preserving null model
   The cross-relation comparison rests on claws per incompatibility triangle varying far less than
   triangle density. Without a null model that is a description, not a finding: a narrow band
   could be what any relation with these degree sequences produces. The null randomises the
   incompatibility graph by double-edge swaps while holding three things fixed:

     - the observed-pair mask, so a pair that was never classified is never invented;
     - the incompatibility degree of every component;
     - and therefore the compatibility degree of every component, since compatible pairs are
       exactly the classified pairs that are not incompatible, and each component's classified
       degree is fixed by the mask.

   A three-state relation cannot be randomised by rewiring one graph alone without either
   breaking the mask or labelling a pair twice; fixing the mask and permuting labels inside it
   avoids both.

   Sampling. One chain per relation, started from the observed graph. Each step proposes one swap;
   a proposal that is not allowed leaves the graph unchanged for that step. With this symmetric
   proposal the stationary distribution is uniform over the graphs with the observed degrees,
   inside the mask, that swaps can reach from the observed graph; whether every such graph is
   reachable is not established. After a burn-in, samples are taken a fixed number of proposals
   apart (THIN), chosen from the measured autocorrelation of the triangle count. Reported: means,
   empirical 2.5th-97.5th percentiles, and the number of samples at or beyond the observed value
   (a count, not a p-value). The output also gives the lag-one autocorrelation of the sampled
   triangle counts, their mean in the first and second half of the samples, the number of
   distinct graphs sampled, and a batch-means Monte Carlo standard error of the null triangle mean
   (ten consecutive batches), as checks.
   Counting only accepted swaps would index the chain by accepted moves, which favours graphs
   from which more swaps succeed.

2. Hub coverage
   Claws per triangle depends on coverage; this measures it. A triangle is *completable* if at
   least one component has all three of its pairs to the triangle's leaves classified; only a
   completable triangle could carry a claw. Claws are reported per completable triangle as well
   as per recorded triangle.

3. Bipartiteness index
   The ionic-liquid relation is described as near-bipartite, quantified by the two edges whose
   deletion makes it two-colourable. The same measure is computed for the other relations. The
   minimum is NP-hard, so this script computes an upper bound from repeated randomised local
   search on the maximum cut. bipartiteness_lower_bounds.py supplies matching lower bounds, so
   every index in the deposited table is exact.

Run:  python3 structural_statistics.py [--samples N] [--il-samples N] [--seed S] [--emit DIR]
"""
import argparse
import collections
import itertools
import random

import motif_statistics as M


# --------------------------------------------------------------------- helpers

def adjacency(edges):
    adj = collections.defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def triangles(edges):
    adj = adjacency(edges)
    out = []
    for u in adj:
        nb = [w for w in adj[u] if w > u]
        for a, b in itertools.combinations(nb, 2):
            if b in adj[a]:
                out.append((u, a, b))
    return out


def claw_count(G_edges, I_edges):
    """Induced claws: a triangle in I with a component compatible with all three leaves."""
    gadj = adjacency(G_edges)
    n = 0
    tris = triangles(I_edges)
    for a, b, c in tris:
        n += len(gadj[a] & gadj[b] & gadj[c])
    return n, len(tris)


# ----------------------------------------------------------- 1. null model

# Chain settings. Every proposal picks two incompatibility edges and one of the two ways to swap
# their endpoints; a proposal that would create a duplicate edge, a self-pair or a pair outside the
# observed-pair mask is rejected and the graph stays as it is for that step. Counting rejected
# proposals as steps makes the proposal symmetric, so the chain's stationary distribution is uniform
# over the incompatibility graphs with the observed degrees, inside the mask, that the swaps can reach.
# (Counting only successful swaps would favour graphs from which more swaps succeed.)
# BURN_IN and THIN are proposals per incompatibility edge. THIN follows the measured autocorrelation
# of the triangle count: below 0.05 within 50 proposals per edge for the alloy, solvent and aqueous
# relations, within about 400 for the polymer corpus and about 3,000 for the ionic liquids.
BURN_IN = 100_000
THIN = {"Polymer blends (corpus)": 1_000, "Ionic liquids": 2_000}
THIN_DEFAULT = 200


def swap_chain(I_edges, mask, rng, burn_in, thin, samples):
    """Yield `samples` incompatibility graphs from one double-edge-swap chain inside the mask,
    preserving every incompatibility degree, after `burn_in` proposals, every `thin` proposals."""
    E = [tuple(sorted(e)) for e in I_edges]
    S = set(E)
    m = len(E)
    rand = rng.random
    accepted = 0

    def steps(k):
        nonlocal accepted
        for _ in range(k):
            i, j = int(rand() * m), int(rand() * m)
            if i == j:
                continue
            (a, b), (c, d) = E[i], E[j]
            if rand() < 0.5:
                c, d = d, c
            if a == c or a == d or b == c or b == d:
                continue
            p = (a, d) if a < d else (d, a)
            q = (c, b) if c < b else (b, c)
            if p in S or q in S or p not in mask or q not in mask:   # never invent an unclassified pair
                continue
            S.discard(E[i])
            S.discard(E[j])
            E[i], E[j] = p, q
            S.add(p)
            S.add(q)
            accepted += 1

    steps(burn_in * m)
    for _ in range(samples):
        steps(thin * m)
        yield E, S
    swap_chain.proposals_accepted = accepted / max(1, (burn_in + thin * samples) * m)


def autocorrelation_lag1(v):
    mu = sum(v) / len(v)
    var = sum((x - mu) ** 2 for x in v)
    return sum((v[i] - mu) * (v[i + 1] - mu) for i in range(len(v) - 1)) / var if var else 0.0


def null_model(name, n, G, I, samples, rng):
    mask = {tuple(sorted(e)) for e in G} | {tuple(sorted(e)) for e in I}
    obs_claws, obs_tri = claw_count(G, I)
    obs_cpt = obs_claws / obs_tri if obs_tri else 0.0
    thin = THIN.get(name, THIN_DEFAULT)
    claws, tris, cpts, distinct = [], [], [], set()
    for E, S in swap_chain(I, mask, rng, BURN_IN, thin, samples):
        distinct.add(frozenset(S))
        c, t = claw_count(mask - S, E)
        claws.append(c)
        tris.append(t)
        cpts.append(c / t if t else 0.0)
    half = len(tris) // 2
    nb = 10                                   # batch means: Monte Carlo standard error of the mean
    bsz = len(tris) // nb
    bm = [sum(tris[i * bsz:(i + 1) * bsz]) / bsz for i in range(nb)]
    bmu = sum(bm) / nb
    mcse = (sum((x - bmu) ** 2 for x in bm) / (nb - 1) / nb) ** 0.5
    return dict(name=name, obs_claws=obs_claws, obs_tri=obs_tri, obs_cpt=obs_cpt,
                claws=claws, tris=tris, cpts=cpts, thin=thin,
                accept=swap_chain.proposals_accepted,
                acf1=autocorrelation_lag1(tris), distinct=len(distinct), mcse=mcse,
                tri_halves=(sum(tris[:half]) / half, sum(tris[half:]) / (len(tris) - half)),
                n_claws_ge=sum(1 for c in claws if c >= obs_claws),
                n_tri_le=sum(1 for t in tris if t <= obs_tri),
                samples=len(claws))


def summarise(d):
    def stats(v):
        v = sorted(v)
        m = sum(v) / len(v)
        sd = (sum((x - m) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5
        return m, sd, v[int(0.025 * len(v))], v[min(len(v) - 1, int(0.975 * len(v)))]
    cm, csd, clo, chi = stats(d["claws"])
    tm, tsd, tlo, thi = stats(d["tris"])
    pm, psd, plo, phi = stats(d["cpts"])
    ge = sum(1 for x in d["cpts"] if x >= d["obs_cpt"]) / len(d["cpts"])
    return cm, csd, clo, chi, tm, tsd, pm, psd, plo, phi, ge


# ------------------------------------------------------- 2. hub coverage

def hub_coverage(n, G, I):
    mask = {tuple(sorted(e)) for e in G} | {tuple(sorted(e)) for e in I}
    nodes = {x for e in mask for x in e}
    gadj = adjacency(G)
    deg = collections.defaultdict(set)
    for u, v in mask:
        deg[u].add(v)
        deg[v].add(u)
    tris = triangles(I)
    completable = 0
    candidate_hubs = 0
    claws = 0
    for a, b, c in tris:
        cands = [h for h in (deg[a] & deg[b] & deg[c]) if h not in (a, b, c)]
        candidate_hubs += len(cands)
        if cands:
            completable += 1
        claws += len(gadj[a] & gadj[b] & gadj[c])
    return dict(triangles=len(tris), completable=completable, candidate_hubs=candidate_hubs,
                claws=claws,
                per_recorded=claws / len(tris) if tris else 0.0,
                per_completable=claws / completable if completable else 0.0,
                mean_candidates=candidate_hubs / len(tris) if tris else 0.0)


# ---------------------------------------------------- 3. bipartiteness

def exact_small_k(edges, kmax=3):
    """Exhaustive check for very small deletion sets, over edges that lie on a triangle.

    Local search on the maximum cut is a heuristic and can overshoot when the minimum is one or
    two edges, as it is for the ionic-liquid relation.
    """
    adj = adjacency(edges)
    tri_edges = set()
    for u in adj:
        for a, b in itertools.combinations(sorted(adj[u]), 2):
            if b in adj[a]:
                tri_edges |= {tuple(sorted(x)) for x in ((u, a), (u, b), (a, b))}
    if not tri_edges:
        return None
    def bipartite(es):
        ad = adjacency(es)
        col = {}
        for s0 in ad:
            if s0 in col:
                continue
            col[s0] = 0
            st = [s0]
            while st:
                u = st.pop()
                for w in ad[u]:
                    if w not in col:
                        col[w] = 1 - col[u]
                        st.append(w)
                    elif col[w] == col[u]:
                        return False
        return True
    E = [tuple(sorted(e)) for e in edges]
    for k in range(1, kmax + 1):
        if len(tri_edges) ** k > 2_000_000:
            break
        for combo in itertools.combinations(sorted(tri_edges), k):
            rem = set(combo)
            if bipartite([e for e in E if e not in rem]):
                return k
    return None


def bipartiteness_upper_bound(edges, rng, restarts=400):
    """Upper bound on the edges that must be deleted to make the graph bipartite."""
    adj = adjacency(edges)
    nodes = list(adj)
    best = None
    for _ in range(restarts):
        side = {v: rng.getrandbits(1) for v in nodes}
        improved = True
        while improved:
            improved = False
            order = nodes[:]
            rng.shuffle(order)
            for v in order:
                same = sum(1 for w in adj[v] if side[w] == side[v])
                other = len(adj[v]) - same
                if same > other:
                    side[v] ^= 1
                    improved = True
        bad = sum(1 for u, v in edges if side[u] == side[v])
        best = bad if best is None else min(best, bad)
        if best == 0:
            break
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", type=int, default=2000,
                    help="null samples per relation; 2,000 is the value used for the deposited tables")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--il-samples", type=int, default=300,
                    help="null samples for the ionic-liquid relation (2,000 proposals per edge apart)")
    ap.add_argument("--emit", metavar="DIR",
                    help="write the three tables as CSV, so no value is transcribed by hand")
    a = ap.parse_args()
    # The batch-means standard error splits the samples into ten equal consecutive batches.
    for flag, k in (("--samples", a.samples), ("--il-samples", a.il_samples)):
        if k < 10 or k % 10:
            ap.error(f"{flag} must be a multiple of 10 and at least 10 (batch-means MCSE uses ten "
                     f"equal batches); got {k}")
    rng = random.Random(a.seed)
    rel = M.relations()

    print("=" * 100)
    print("1. DEGREE-PRESERVING NULL MODEL  (mask fixed, incompatibility degrees fixed; one swap chain "
          f"per relation, {BURN_IN:,} burn-in proposals per edge)")
    print("=" * 100)
    null_rows, hub_rows, bip_rows = [], [], []
    print(f"{'relation':30s}{'claws obs':>10s}{'null mean':>11s}{'2.5-97.5 pct':>15s}"
          f"{'tri obs':>8s}{'null mean':>11s}{'2.5-97.5 pct':>15s}{'c/tri obs':>10s}{'c/tri null':>20s}")
    for name, (n, G, I) in rel.items():
        reps = a.il_samples if len(I) > 500 else a.samples
        d = null_model(name, n, G, I, reps, rng)
        cm, csd, clo, chi, tm, tsd, pm, psd, plo, phi, ge = summarise(d)
        tlo, thi = sorted(d["tris"])[int(0.025 * reps)], sorted(d["tris"])[min(reps - 1, int(0.975 * reps))]
        null_rows.append([name, d["obs_claws"], round(cm, 2), clo, chi, d["obs_tri"],
                          round(tm, 2), tlo, thi, round(d["obs_cpt"], 2), round(pm, 2), round(plo, 2),
                          round(phi, 2), d["n_claws_ge"], d["n_tri_le"], d["samples"], BURN_IN,
                          d["thin"], round(d["accept"], 4), round(d["acf1"], 3), d["distinct"],
                          round(d["mcse"], 2)])
        print(f"{name:30s}{d['obs_claws']:>10d}{cm:>11.1f}{f'[{clo}, {chi}]':>15s}"
              f"{d['obs_tri']:>8d}{tm:>11.1f}{f'[{tlo}, {thi}]':>15s}{d['obs_cpt']:>10.2f}"
              f"{f'{pm:.2f} [{plo:.2f}, {phi:.2f}]':>20s}")
        print(f"{'':30s}{d['samples']} samples {d['thin']} proposals per edge apart; claws >= observed in "
              f"{d['n_claws_ge']}, triangles <= observed in {d['n_tri_le']}; proposals accepted "
              f"{d['accept']:.4f}; distinct graphs sampled {d['distinct']}; Monte Carlo standard error "
              f"of the null triangle mean {d['mcse']:.2f} (10 batch means); triangle autocorrelation "
              f"between samples {d['acf1']:.3f}; mean "
              f"triangles in the first and second half of the samples {d['tri_halves'][0]:.1f}, "
              f"{d['tri_halves'][1]:.1f}")
    print("  Ranges are empirical 2.5th-97.5th percentiles of the null samples; the counts of samples at "
          "or beyond the observed value are reported as counts, not as p-values.")

    print()
    print("=" * 100)
    print("2. HUB COVERAGE  (a triangle is completable if some component has all three "
          "hub-to-leaf pairs classified)")
    print("=" * 100)
    print(f"{'relation':30s}{'triangles':>10s}{'completable':>13s}{'%':>7s}"
          f"{'mean candidate hubs':>21s}{'claws/recorded tri':>20s}{'claws/completable':>19s}")
    for name, (n, G, I) in rel.items():
        h = hub_coverage(n, G, I)
        pct = 100 * h["completable"] / h["triangles"] if h["triangles"] else 0
        hub_rows.append([name, h["triangles"], h["completable"], round(pct, 1),
                         round(h["mean_candidates"], 2), round(h["per_recorded"], 3),
                         round(h["per_completable"], 3) if h["completable"] else ""])
        print(f"{name:30s}{h['triangles']:>10d}{h['completable']:>13d}{pct:>7.1f}"
              f"{h['mean_candidates']:>21.1f}{h['per_recorded']:>20.2f}"
              f"{h['per_completable']:>19.2f}")

    print()
    print("=" * 100)
    print("3. BIPARTITENESS OF THE INCOMPATIBILITY GRAPH  (upper bound on edges to delete)")
    print("=" * 100)
    print(f"{'relation':30s}{'|E(I)|':>9s}{'triangles':>11s}{'edges to delete':>17s}"
          f"{'index':>9s}{'bipartite?':>12s}")
    for name, (n, G, I) in rel.items():
        E = [tuple(sorted(e)) for e in I]
        b = bipartiteness_upper_bound(E, rng)
        exact = exact_small_k(E)
        if exact is not None:
            b = min(b, exact)
        idx = b / len(I) if I else 0
        bip_rows.append([name, len(I), len(triangles(I)), b, round(idx, 4),
                         "exact" if exact is not None and b == exact else "upper bound"])
        print(f"{name:30s}{len(I):>9d}{len(triangles(I)):>11d}{b:>17d}{idx:>9.4f}"
              f"{('yes' if b == 0 else 'no'):>12s}")
    if a.emit:
        import csv, os
        def w(fn, header, rows):
            with open(os.path.join(a.emit, fn), "w", newline="") as fh:
                c = csv.writer(fh)
                c.writerow(header)
                c.writerows(rows)
            print(f"  wrote {os.path.join(a.emit, fn)}")
        w("structural_null_model.csv",
          ["relation", "observed_claws", "null_claws_mean", "null_claws_p2.5", "null_claws_p97.5",
           "observed_triangles", "null_triangles_mean", "null_triangles_p2.5", "null_triangles_p97.5",
           "observed_claws_per_triangle", "null_cpt_mean", "null_cpt_p2.5", "null_cpt_p97.5",
           "null_samples_claws_ge_observed", "null_samples_triangles_le_observed", "samples",
           "burn_in_proposals_per_edge", "thin_proposals_per_edge", "proposals_accepted",
           "triangle_autocorrelation_lag1", "distinct_sampled_graphs", "null_triangles_mean_mcse"],
          null_rows)
        w("structural_hub_coverage.csv",
          ["relation", "triangles", "completable_triangles", "percent_completable",
           "mean_candidate_hubs_per_triangle", "claws_per_recorded_triangle",
           "claws_per_completable_triangle"], hub_rows)
        w("structural_bipartiteness.csv",
          ["relation", "incompatible_edges", "triangles", "edges_to_delete_for_bipartite",
           "edge_bipartiteness_index", "basis"], bip_rows)
    print("\n  The minimum is NP-hard; these are upper bounds from randomised local search on the")
    print("  maximum cut, so the true index is at most the value shown.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
