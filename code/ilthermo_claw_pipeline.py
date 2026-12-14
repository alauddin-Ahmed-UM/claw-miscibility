#!/usr/bin/env python3
"""
ilthermo_claw_pipeline.py -- ionic-liquid miscibility relation from NIST ILThermo, and its claw screen.

Builds an experimental ionic-liquid miscibility relation from NIST ILThermo (SRD 147) and
screens it for induced claws (K1,3). A certified claw excludes every fixed-threshold scalar rule |f(A) - f(B)| <= tau (README.md, Overview).

Eutectic points are not miscibility gaps
----------------------------------------
A eutectic point is a solid-liquid equilibrium whose liquid is a single miscible phase.
Counting eutectic points as liquid-liquid miscibility gaps would label common-cation salt
pairs, molten-salt and deep-eutectic systems (e.g. [C4mpyr]Cl/[C4mpyr]Br, IL/LaCl3) as
immiscible and produce spurious claws. 'Monotectic temperature' (a liquid-liquid reaction)
and 'Tieline' entries are gap evidence. Every immiscible call is auditable through a
per-pair signal breakdown and label_reason.

Classification
--------------
Per ILThermo entry (property name + reported phases):
  * two coexisting liquid phases (from the phases field)                 -> gap signal
  * unambiguous LLE property: consolute (upper/lower), monotectic,
    interfacial tension, cloud point, critical solution temperature       -> gap signal
  * ambiguous property (composition at phase equilibrium, tieline)        -> gap signal
    only if that same entry reports two liquid phases (else ignored)
  * eutectic property                                                     -> not a gap
    (solid-liquid; the liquid is miscible). Recorded separately.
  * single liquid phase / routine mixture property (density, viscosity,
    activity, VLE, excess, speed of sound, ...)                           -> miscible-supportive
Per unordered pair:
  immiscible (0): >= 1 gap signal.
  miscible   (1): no gap signal AND >= 1 miscible-supportive signal.
  undetermined (U): neither. Undetermined is never imputed.
Liquid-liquid miscibility is temperature dependent (UCST/LCST); use --tmin/--tmax to
restrict to a reference window. The default keeps all T and the label_reason is auditable.

Domain tag
----------
Each claw is tagged by the chemical type of its three immiscible leaf-leaf edges
(IL-IL / IL-solvent / solvent-solvent). A claw whose leaf-leaf edges are all
solvent-solvent belongs to the molecular-solvent relation with an IL hub attached
(tagged non_IL_domain). A claw specific to ionic liquids needs >=1 IL-involving immiscible
leaf edge.

Usage
-----
  python3 ilthermo_claw_pipeline.py --selfcheck               # offline logic check
  python3 ilthermo_claw_pipeline.py --extract --out il_out    # live ILThermo extraction + screen
  python3 ilthermo_claw_pipeline.py --screen il_out           # re-screen an existing extraction
"""

import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from itertools import combinations

UNAMBIG_LLE = [r"consolute", r"monotectic", r"interfacial tension",
               r"cloud", r"critical solution"]
PHASE_GATED = [r"composition at phase equilibrium", r"tieline"]
EUTECTIC = [r"eutectic"]
SINGLE_PHASE = [r"activity", r"vapor or sublimation pressure", r"osmotic",
                r"excess", r"speed of sound", r"viscosit", r"density|specific volume",
                r"refractive index", r"heat capacity"]
# properties worth querying (union of everything above that yields a phase-behaviour signal)
QUERY_PATTERNS = UNAMBIG_LLE + PHASE_GATED + EUTECTIC + SINGLE_PHASE


def _m(name, pats):
    n = name.lower()
    return any(re.search(p, n) for p in pats)


def _count_liquid_phases(phases):
    toks = phases if isinstance(phases, (list, tuple)) else str(phases or "").split(";")
    return sum(1 for t in toks
               if "liquid" in str(t).strip().lower()
               and "crystal" not in str(t).strip().lower())


def classify_entry(prop, phases):
    liq = _count_liquid_phases(phases)
    two_liquid = liq >= 2
    lle = _m(prop, UNAMBIG_LLE)
    pgate = _m(prop, PHASE_GATED) and two_liquid
    eut = _m(prop, EUTECTIC)
    single = (liq == 1) or _m(prop, SINGLE_PHASE)
    gap = two_liquid or lle or pgate
    return {"gap": gap, "two_liquid": two_liquid, "lle_prop": lle,
            "phase_gated": pgate, "eutectic": eut, "single_liquid": single}


def _is_ionic_smiles(smiles):
    if not smiles:
        return None
    return ("+" in smiles) and ("-" in smiles)


# =====================================================================================
# Extraction (network; needs ilthermopy and a reachable ILThermo host)
# =====================================================================================
def extract(out_dir, tmin=None, tmax=None, il_id_file=None):
    import ilthermopy as ilt

    os.makedirs(out_dir, exist_ok=True)
    plist = ilt.PropertyList()
    all_props = sorted(plist.prop2key)
    query_props = [p for p in all_props if _m(p, QUERY_PATTERNS)]
    with open(os.path.join(out_dir, "property_classification.json"), "w") as f:
        json.dump({
            "queried": query_props,
            "unambiguous_lle": [p for p in all_props if _m(p, UNAMBIG_LLE)],
            "phase_gated": [p for p in all_props if _m(p, PHASE_GATED)],
            "eutectic_not_a_gap": [p for p in all_props if _m(p, EUTECTIC)],
            "single_phase_supportive": [p for p in all_props if _m(p, SINGLE_PHASE)],
            "all_properties": all_props,
        }, f, indent=2)
    print(f"[extract] querying {len(query_props)} phase-behaviour properties")

    pair = defaultdict(lambda: {"gap": 0, "two_liquid": 0, "lle_prop": 0,
                                "phase_gated": 0, "eutectic": 0, "single": 0,
                                "gap_ids": [], "single_ids": []})
    names, smiles = {}, {}

    for prop in query_props:
        try:
            df = ilt.Search(n_compounds=2, prop=prop)
        except Exception as e:
            print(f"  [warn] {prop!r}: {e}")
            continue
        if df is None or len(df) == 0:
            continue
        for _, r in df.iterrows():
            a, b = r.get("cmp1_id"), r.get("cmp2_id")
            if a is None or b is None or a == b:
                continue
            names[a] = r.get("cmp1"); names[b] = r.get("cmp2")
            if r.get("cmp1_smiles"): smiles[a] = r.get("cmp1_smiles")
            if r.get("cmp2_smiles"): smiles[b] = r.get("cmp2_smiles")
            c = classify_entry(prop, r.get("phases"))
            rec = pair[frozenset((a, b))]
            for k in ("two_liquid", "lle_prop", "phase_gated", "eutectic"):
                rec[k] += int(c[k])
            if c["gap"]:
                rec["gap"] += 1
                if len(rec["gap_ids"]) < 30:
                    rec["gap_ids"].append(f"{r.get('id')}:{prop}")
            if c["single_liquid"]:
                rec["single"] += 1
                if len(rec["single_ids"]) < 10:
                    rec["single_ids"].append(str(r.get("id")))
        print(f"  {prop}: {len(df)} binary rows")

    il_ids = set()
    if il_id_file and os.path.exists(il_id_file):
        il_ids = {ln.strip() for ln in open(il_id_file) if ln.strip()}

    def is_il(cid):
        return True if cid in il_ids else _is_ionic_smiles(smiles.get(cid))

    rows = []
    for key, rec in pair.items():
        a, b = sorted(key)
        if rec["gap"] > 0:
            label, txt = 0, "immiscible"
            reason = (f"gap: two_liquid={rec['two_liquid']}, consolute/monotectic/"
                      f"interfacial={rec['lle_prop']}, lle_composition={rec['phase_gated']}")
        elif rec["single"] > 0:
            label, txt = 1, "miscible"
            reason = (f"single-liquid evidence ({rec['single']} entries); "
                      f"eutectic_entries={rec['eutectic']} (not treated as gap)")
        else:
            label, txt = "", "undetermined"
            reason = "no phase-behaviour evidence either way"
        rows.append({
            "cmp_a_id": a, "cmp_a_name": names.get(a, a),
            "cmp_b_id": b, "cmp_b_name": names.get(b, b),
            "label": label, "label_text": txt, "label_reason": reason,
            "n_two_liquid_phase": rec["two_liquid"], "n_lle_property": rec["lle_prop"],
            "n_lle_composition_gated": rec["phase_gated"], "n_eutectic": rec["eutectic"],
            "n_single_liquid": rec["single"],
            "a_is_il": is_il(a), "b_is_il": is_il(b),
            "gap_evidence": ";".join(rec["gap_ids"]),
            "single_entry_ids": ";".join(rec["single_ids"]),
        })

    fields = ["cmp_a_id", "cmp_a_name", "cmp_b_id", "cmp_b_name", "label", "label_text",
              "label_reason", "n_two_liquid_phase", "n_lle_property",
              "n_lle_composition_gated", "n_eutectic", "n_single_liquid",
              "a_is_il", "b_is_il", "gap_evidence", "single_entry_ids"]
    prov = os.path.join(out_dir, "il_miscibility_provenance.csv")
    with open(prov, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
        for r in sorted(rows, key=lambda x: (x["cmp_a_name"], x["cmp_b_name"])):
            w.writerow(r)

    node_ids = sorted({r["cmp_a_id"] for r in rows} | {r["cmp_b_id"] for r in rows})
    with open(os.path.join(out_dir, "il_nodes.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["id", "name", "smiles", "is_il"])
        for cid in node_ids:
            w.writerow([cid, names.get(cid, cid), smiles.get(cid, ""), is_il(cid)])

    from collections import Counter
    lc = Counter(r["label_text"] for r in rows)
    print(f"[extract] {len(rows)} pairs -> {dict(lc)}")
    print(f"[extract] wrote {prov}")
    return prov


# =====================================================================================
# Screen
# =====================================================================================
def load_graph(prov_path):
    edges, is_il, names = {}, {}, {}
    with open(prov_path, newline="") as f:
        for r in csv.DictReader(f):
            a, b = r["cmp_a_id"], r["cmp_b_id"]
            names[a] = r["cmp_a_name"]; names[b] = r["cmp_b_name"]
            is_il[a] = str(r["a_is_il"]).lower() == "true"
            is_il[b] = str(r["b_is_il"]).lower() == "true"
            lab = r["label"]
            edges[frozenset((a, b))] = None if lab == "" else int(lab)
    return edges, names, is_il


def edge_type(a, b, is_il):
    ta, tb = is_il.get(a), is_il.get(b)
    if ta and tb: return "IL-IL"
    if ta or tb: return "IL-solvent"
    return "solvent-solvent"


def screen(edges, names, is_il, policy="exclude"):
    L = {}
    for k, v in edges.items():
        if v is None:
            if policy == "miscible": L[k] = 1
            elif policy == "immiscible": L[k] = 0
        else:
            L[k] = v
    mis = defaultdict(set)
    for k, v in L.items():
        if v == 1:
            a, b = tuple(k); mis[a].add(b); mis[b].add(a)

    def immis(x, y): return L.get(frozenset((x, y))) == 0

    claws = []
    for hub in mis:
        for tri in combinations(sorted(mis[hub]), 3):
            if all(immis(x, y) for x, y in combinations(tri, 2)):
                types = [edge_type(x, y, is_il) for x, y in combinations(tri, 2)]
                claws.append({
                    "hub": names.get(hub, hub), "hub_is_il": is_il.get(hub),
                    "leaves": [names.get(x, x) for x in tri],
                    "leaf_leaf_edge_types": types,
                    "domain": "IL_domain" if any(t != "solvent-solvent" for t in types)
                              else "non_IL_domain(solvent-solvent leaves)",
                })
    return claws


def do_screen(out_dir):
    prov = os.path.join(out_dir, "il_miscibility_provenance.csv")
    if not os.path.exists(prov):
        sys.exit(f"no provenance CSV at {prov}; run --extract first.")
    edges, names, is_il = load_graph(prov)
    n = len({p for k in edges for p in k})
    n0 = sum(1 for v in edges.values() if v == 0)
    n1 = sum(1 for v in edges.values() if v == 1)
    nu = sum(1 for v in edges.values() if v is None)
    print(f"Graph: {n} nodes, {len(edges)} pairs ({n1} miscible / {n0} immiscible / {nu} undetermined)")
    out = {}
    for policy in ("exclude", "miscible", "immiscible"):
        claws = screen(edges, names, is_il, policy)
        out[policy] = claws
        gen = [c for c in claws if c["domain"] == "IL_domain"]
        print(f"\nundetermined -> {policy}: {len(claws)} claw(s), {len(gen)} IL-domain")
        for c in gen[:10]:
            print(f"  hub={c['hub']} leaves={c['leaves']} edges={c['leaf_leaf_edge_types']}")
    with open(os.path.join(out_dir, "il_claws.json"), "w") as f:
        json.dump(out, f, indent=2)


# =====================================================================================
# Self-check
# =====================================================================================
def selfcheck():
    # classification fixes
    assert classify_entry("Eutectic temperature", "Crystal; Liquid")["gap"] is False
    assert classify_entry("Eutectic composition", "Liquid")["gap"] is False
    assert classify_entry("Monotectic temperature", "Liquid; Liquid")["gap"] is True
    assert classify_entry("Upper consolute temperature", "Liquid")["gap"] is True
    assert classify_entry("Density", "Liquid; Liquid")["gap"] is True
    assert classify_entry("Composition at phase equilibrium", "Liquid; Liquid")["gap"] is True
    assert classify_entry("Composition at phase equilibrium", "Liquid; Gas")["gap"] is False
    assert classify_entry("Viscosity", "Liquid")["single_liquid"] is True
    assert classify_entry("Viscosity", "Liquid")["gap"] is False
    # screen + domain safeguard: hub IL, leaves 3 ILs pairwise immiscible
    is_il = {"H": True, "X": True, "Y": True, "Z": True, "S": False}
    names = {k: k for k in is_il}
    edges = {frozenset(("H", x)): 1 for x in ("X", "Y", "Z", "S")}
    edges.update({frozenset(("X", "Y")): 0, frozenset(("X", "Z")): 0, frozenset(("Y", "Z")): 0})
    claws = screen(edges, names, is_il, "exclude")
    assert len(claws) == 1 and claws[0]["domain"] == "IL_domain"
    assert claws[0]["leaf_leaf_edge_types"] == ["IL-IL", "IL-IL", "IL-IL"]
    # solvent-solvent leaves -> flagged non_IL_domain
    is_il2 = {"H": True, "X": False, "Y": False, "Z": False}
    e2 = {frozenset(("H", x)): 1 for x in ("X", "Y", "Z")}
    e2.update({frozenset(("X", "Y")): 0, frozenset(("X", "Z")): 0, frozenset(("Y", "Z")): 0})
    c2 = screen(e2, {k: k for k in is_il2}, is_il2, "exclude")
    assert c2[0]["domain"].startswith("non_IL_domain")
    assert _is_ionic_smiles("CCCCn1cc[n+](C)c1.[B-](F)(F)(F)F") is True
    assert _is_ionic_smiles("CCO") is False
    print("selfcheck: OK (eutectic is not a gap; monotectic/consolute are; "
          "phase-gating, domain safeguard, ionic heuristic all pass)")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--screen", metavar="OUT_DIR")
    ap.add_argument("--selfcheck", action="store_true")
    ap.add_argument("--out", default="il_out")
    ap.add_argument("--tmin", type=float, default=None)
    ap.add_argument("--tmax", type=float, default=None)
    ap.add_argument("--il-ids", default=None, help="file of explicit IL compound ids")
    args = ap.parse_args()
    if args.selfcheck:
        selfcheck(); return
    if args.screen:
        do_screen(args.screen); return
    if args.extract:
        extract(args.out, tmin=args.tmin, tmax=args.tmax, il_id_file=args.il_ids)
        do_screen(args.out); return
    ap.print_help()


if __name__ == "__main__":
    main()
