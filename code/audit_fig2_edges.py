#!/usr/bin/env python3
"""
audit_fig2_edges.py -- edge-level evidence for the three claws drawn in Fig. 2.

For each of the 18 drawn pairs this script reads the classification from every deposited
file that records it, checks that the files agree with each other and with the class drawn,
and writes one row per pair. It stops on any disagreement. Nothing is inferred: a pair is
reported with the evidence the deposit holds for it, and the column `primary_check` states
exactly what has and has not been re-read in the original source.
"""
import csv, os
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "data")
OUT = os.path.join(HERE, "..", "data", "fig2_witness_edges.csv")

rows_out = []


def emit(**kw):
    rows_out.append(kw)


# ---------------------------------------------------------------- alloys
prov = {frozenset((r["elem_a"], r["elem_b"])): r
        for r in csv.DictReader(open(f"{D}/01_alloys/alloy_miscibility_provenance.csv"))}
M = list(csv.reader(open(f"{D}/01_alloys/alloy_miscibility_matrix_44x44.csv")))
ix = {n: i for i, n in enumerate(M[0])}; mat = {r[0]: r for r in M[1:]}
PM = list(csv.reader(open(f"{D}/01_alloys/alloy_provenance_matrix_44x44.csv")))
pix = {n: i for i, n in enumerate(PM[0])}; pmat = {r[0]: r for r in PM[1:]}
# systems named in the source (Zhang et al., Sci. Rep. 7:9577) as disagreements or HTFP-only
SRC_T1 = {"Ag-Hg", "Au-Cr", "Au-Hg", "Cd-Cu", "Cd-Nb", "Co-Cr", "Co-Ir", "Co-Os", "Co-Rh", "Co-Ru",
          "Cr-Fe", "Cr-Mn", "Cr-Re", "Cr-Ru", "Cr-Tc", "Cr-Zn", "Cu-Hg", "Cu-Nb", "Fe-Os", "Fe-Ru",
          "Hf-V", "Hg-Mn", "Hg-Ni", "Hg-Zn", "Mn-W", "Mn-Y", "Mo-Sc", "Mo-Tc", "Ni-Re", "Os-Pt",
          "Re-W", "Sc-Y", "Tc-W", "Ti-Zr", "V-Zr"}
SRC_T2 = {"Au-Cr", "Au-Os", "Cd-Co", "Cd-Ir", "Cd-Mn", "Ce-Fe", "Ce-Re", "Co-Os", "Co-Re", "Cr-Mn",
          "Cu-Hg", "Cu-Ni", "Eu-Fe", "Eu-Mn", "Fe-Nd", "Fe-Os", "Fe-Pr", "Fe-Ru", "Hf-Sc", "Hf-Ti",
          "Hg-Ni", "Hg-Zn", "Ir-Rh", "Mn-Mo", "Mn-W", "Mn-Yb", "Mo-V", "Mo-Zn", "Nb-Ta", "Ni-Re",
          "Ni-Tc", "Os-Pt", "Os-Rh", "Os-Ru", "Os-Tc", "Os-Zn", "Pd-Pt", "Pd-Re", "Pr-Re", "Re-Rh",
          "Re-Tc", "Rh-Ru", "Sc-Zr", "Ti-Zr", "Ce-Tc", "Pr-Tc"}
SRC_HTFP_ONLY = {"Ag-Mn", "Au-Cr", "Fe-Os", "Fe-Ru", "Mn-W", "Os-Pt", "Ta-Ti"}
hub, leaves = "Au", ["Ag", "Cu", "V"]
for u, v in [(hub, l) for l in leaves] + list(combinations(leaves, 2)):
    role = "hub-leaf" if hub in (u, v) else "leaf-leaf"
    want = "compatible" if role == "hub-leaf" else "incompatible"
    r = prov[frozenset((u, v))]
    m = mat[u][ix[v]]; t = pmat[u][pix[v]]
    lab = {"1": "compatible", "0": "incompatible"}[r["miscible"]]
    assert lab == want and m == r["miscible"] and t == r["provenance_tier"] == "A_grounded", (u, v)
    assert r["in_table1_outlier"] == "False" and r["in_table2_miedema_conflict"] == "False"
    key = "-".join(sorted((u, v)))
    assert key not in SRC_T1 and key not in SRC_T2 and key not in SRC_HTFP_ONLY
    emit(relation="Binary alloys", role=role, pair=f"{u}–{v}", drawn=want,
         deposit=f"alloy_miscibility_provenance.csv: {r['classification']}, tier {r['provenance_tier']}, "
                 f"not outlier, no Miedema conflict; matrix = {m}; provenance matrix = {t}",
         source="Zhang et al., Sci. Rep. 7, 9577 (2017)",
         conditions="equilibrium classification from assessed phase diagrams, calorimetry and HTFP; "
                    "aggregated over temperature and composition",
         primary_check="main text re-read (open access): system absent from Table 1 (35 phase-diagram/"
                       "HTFP disagreements) and Table 2 (46 Miedema disagreements), and not among the 7 "
                       "systems assigned from HTFP alone; cell not yet read in source SI",
         source_locator=("Sci. Rep. 7:9577, SI Table S2 (the 262 immiscible systems): "
                         + ("system must be listed" if role == "leaf-leaf" else "system must be absent")),
         author_source_check="")

# ---------------------------------------------------------------- aqueous
P = {frozenset((r["comp_a_name"], r["comp_b_name"])): r
     for r in csv.DictReader(open(f"{D}/04_aqueous_multiphase/amps_miscibility_provenance.csv"))}
Wt = {r["pair"]: r for r in csv.DictReader(open(f"{D}/04_aqueous_multiphase/amps_witness_provenance.csv"))}
hub, leaves = "polyacrylamide", ["Ficoll", "dextran", "hydroxyethyl cellulose"]
for u, v in [(hub, l) for l in leaves] + list(combinations(leaves, 2)):
    role = "hub-leaf" if hub in (u, v) else "leaf-leaf"
    want = "compatible" if role == "hub-leaf" else "incompatible"
    r = P[frozenset((u, v))]
    w = Wt.get(f"{u}--{v}") or Wt.get(f"{v}--{u}")
    lab = {"miscible": "compatible", "immiscible": "incompatible"}[r["label_text"]]
    assert lab == want and w["label_text"] == r["label_text"], (u, v)
    status = f"; source status: {r['immiscible_status']}" if r["immiscible_status"] else ""
    emit(relation="Aqueous multiphase", role=role, pair=f"{u}–{v}", drawn=want,
         deposit=f"amps_miscibility_provenance.csv: {r['label_text']}{status}; "
                 f"amps_witness_provenance.csv agrees ({w['note']})",
         source=r["source"],
         conditions="single two-component screen: equal volumes of stock solutions vortexed 30 s, "
                    "centrifuged (typically <5 min at 2000 g), ambient conditions; temperature not varied",
         primary_check=("main text re-read (PMC3881359): names dextran/Ficoll as a known two-phase "
                        "system, consistent with this cell; cell not yet read in source Fig. 1 / Table S2"
                        if {u, v} == {"Ficoll", "dextran"} else
                        "main text re-read (PMC3881359) for method; cell not yet read in source Fig. 1 / Table S2"),
         source_locator=("J. Am. Chem. Soc. 134:9094, Fig. 1 (561-cell screen; grey = miscible, red = "
                         "phase separation, blue = gel/precipitate)"
                         + ("; Table S2 (two-phase systems)" if role == "leaf-leaf" else "")),
         author_source_check="")

# ---------------------------------------------------------------- solvents
S = list(csv.reader(open(f"{D}/02_solvents/solvent_miscibility_matrix.csv")))
six = {n: i for i, n in enumerate(S[0])}; smat = {r[0]: r for r in S[1:]}
audit = list(csv.DictReader(open(f"{D}/02_solvents/Table_S4_audit_summary.csv")))
touched = {frozenset((a["Solvent_A"].lower(), a["Solvent_B"].lower())) for a in audit}
hub, leaves = "Isopropanol", ["Glycerol", "Hexane", "Propylene Carbonate"]
disp = {"Isopropanol": "isopropanol", "Glycerol": "glycerol", "Hexane": "n-hexane",
        "Propylene Carbonate": "propylene carbonate"}
for u, v in [(hub, l) for l in leaves] + list(combinations(leaves, 2)):
    role = "hub-leaf" if hub in (u, v) else "leaf-leaf"
    want = "compatible" if role == "hub-leaf" else "incompatible"
    val = smat[u][six[v]].strip(); val2 = smat[v][six[u]].strip()
    assert val == val2
    lab = {"1.0": "compatible", "0.0": "incompatible"}[val]
    assert lab == want and frozenset((u.lower(), v.lower())) not in touched, (u, v)
    emit(relation="Molecular solvents", role=role, pair=f"{disp[u]}–{disp[v]}", drawn=want,
         deposit=f"solvent_miscibility_matrix.csv: {val} (symmetric); not among the 35 cells "
                 f"changed in Table_S4_audit_summary.csv",
         source="Clavilier, Foy & Byrne, Green Chem. 27, 12151 (2025)",
         conditions="visual assessment, 1.0 mL + 1.0 mL, shaken, room temperature "
                    "(deposit SI records 18–20 °C), atmospheric pressure",
         primary_check="source methods re-read (visual 1:1, room temperature); cell not yet read in "
                       "the source miscibility table",
         source_locator="Green Chem. 27:12151, updated miscibility table (main-text figure)",
         author_source_check="")

assert len(rows_out) == 18

# Source-cell sign-off. Fill data/fig2_source_checks.csv (columns: pair, source_value, checked_on,
# checked_by) by reading each cell in the original source; source_value must be "compatible" or
# "incompatible". Any disagreement with the drawn class stops the run.
SIGN = os.path.join(D, "fig2_source_checks.csv")
signed = {}
if os.path.exists(SIGN):
    for r in csv.DictReader(open(SIGN, encoding="utf-8")):
        if r["source_value"].strip():
            signed[r["pair"]] = r
for row in rows_out:
    r = signed.get(row["pair"])
    if r:
        assert r["source_value"].strip() == row["drawn"], (row["pair"], r["source_value"])
        row["author_source_check"] = f"{r['source_value']} ({r['checked_by']}, {r['checked_on']})"
if not os.path.exists(SIGN):
    with open(SIGN, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["pair", "source_value", "checked_on", "checked_by"])
        for row in rows_out:
            w.writerow([row["pair"], "", "", ""])
n_signed = sum(1 for row in rows_out if row["author_source_check"])
keys = ["relation", "role", "pair", "drawn", "deposit", "source", "conditions", "primary_check",
        "source_locator", "author_source_check"]
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows_out)
print(f"18/18 drawn classifications agree with every deposited file that records them -> {OUT}")
print(f"{n_signed}/18 checked against the original source cell"
      + ("" if n_signed == 18 else f"; fill {SIGN} to complete the audit"))
