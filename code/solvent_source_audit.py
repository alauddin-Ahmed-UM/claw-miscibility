#!/usr/bin/env python3
"""
solvent_source_audit.py -- check every deposited solvent descriptor against the primary source.

The solvent domain draws on Clavilier, Foy & Byrne, Green Chem. 2025, 27, 12151-12159
(DOI 10.1039/D5GC02901E, open access CC BY 3.0). Its supplementary information supplies
Table S2: for each of the 37 solvents, the three Hansen parameters and the relative energy
distance Ra from water. Table S2 supplies nothing else: no CAS numbers, no molecular
weights, no molar volumes and no permittivities. Those four columns of
solvent_properties.csv were therefore curated from other sources, and this script separates
the transcribed columns from the curated ones.

Three checks:

  1. Solvent set and ordering match Table S2 exactly.
  2. dD, dP, dH match Table S2 exactly (111 values).
  3. Ra_from_water_S2 equals the source's own Equation 1 evaluated on the source's own
     Hansen parameters:

         Ra^2 = 4(dD - dD_water)^2 + (dP - dP_water)^2 + (dH - dH_water)^2

     The deposited column is a recomputation, not a transcription. It agrees with
     Equation 1 for all 37 solvents. The printed Table S2 does not: six of its rows are
     0.1 higher than its own equation gives, consistent with rounding an intermediate
     before the final round. Those six rows are reported below; the difference comes from
     the source. Ra is not an input to any model in descriptor_model_benchmark.py; it sets
     the display order of the source's Table 2.

Run: python3 solvent_source_audit.py
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PROPS = os.path.join(HERE, "..", "data", "02_solvents", "solvent_properties.csv")

# Transcribed from Table S2 of the source SI. Order as printed (increasing Ra from water).
TABLE_S2 = [
    ("Water", 15.5, 16.0, 42.3, 0.0), ("Glycerol", 17.4, 11.3, 27.2, 16.3),
    ("Methanol", 14.7, 12.3, 22.3, 20.4), ("Ethanol", 15.8, 8.8, 19.4, 24.0),
    ("Isopropanol", 15.8, 6.1, 16.4, 27.7), ("n-Butanol", 16.0, 5.7, 15.8, 28.5),
    ("Formic acid", 14.6, 10.0, 14.0, 29.0), ("t-Butanol", 15.2, 5.1, 14.7, 29.7),
    ("Acetic Acid", 14.5, 8.0, 13.5, 30.0), ("Ethyl Lactate", 16.0, 7.6, 12.5, 31.0),
    ("DMSO", 18.4, 16.4, 10.2, 32.6), ("DMC", 15.5, 8.6, 9.7, 33.4),
    ("NMP", 18.0, 12.3, 7.2, 35.7), ("GVL", 16.8, 16.5, 6.7, 35.7),
    ("Acetone", 15.5, 10.4, 7.0, 35.7), ("1,4-Dioxane", 17.1, 6.8, 7.8, 35.9),
    ("THF", 16.8, 5.7, 8.0, 35.9), ("Cyrene", 18.9, 12.4, 7.1, 36.0),
    ("Acetonitrile", 15.3, 18.0, 6.1, 36.3), ("DCM", 17.0, 7.3, 7.1, 36.4),
    ("Diethyl Succinate", 16.3, 5.9, 7.1, 36.7), ("Ethyl Acetate", 15.8, 5.3, 7.2, 36.7),
    ("Anisole", 17.8, 4.4, 6.9, 37.5), ("MEK", 16.0, 9.0, 5.1, 37.9),
    ("n-Butyl Acetate", 15.8, 3.7, 6.3, 38.1), ("Cyclohexanone", 17.8, 8.4, 5.1, 38.3),
    ("Chloroform", 17.8, 3.1, 5.7, 39.1), ("Propylene Carbonate", 20.0, 18.0, 4.1, 39.3),
    ("2,5-Dimethylfuran", 17.1, 4.5, 4.7, 39.5), ("MIBK", 15.3, 6.1, 4.1, 39.5),
    ("2-MeTHF", 16.9, 5.0, 4.3, 39.7), ("Diethyl Ether", 14.5, 2.9, 4.6, 40.0),
    ("TMO", 15.6, 2.3, 2.4, 42.2), ("p-Cymene", 17.4, 2.3, 2.4, 42.4),
    ("Toluene", 18.0, 1.4, 2.0, 43.2), ("Hexane", 14.9, 0.0, 0.0, 45.2),
    ("Isooctane", 14.1, 0.0, 0.0, 45.3),
]

# Columns the source SI does not provide at all; curated externally.
NOT_IN_SOURCE = ["CAS", "MW_g_mol", "Vm_mL_mol", "permittivity"]


def ra_from_equation_1(dD, dP, dH, water):
    wD, wP, wH = water
    return math.sqrt(4 * (dD - wD) ** 2 + (dP - wP) ** 2 + (dH - wH) ** 2)


def main():
    dep = list(csv.DictReader(open(PROPS)))
    fails = 0

    print(f"Deposited rows: {len(dep)}   Table S2 rows: {len(TABLE_S2)}")
    if len(dep) != len(TABLE_S2):
        print("  [FAIL] row count differs")
        return 1

    print("\n1. Solvent set and ordering")
    for d, s in zip(dep, TABLE_S2):
        if d["solvent"].strip().lower() != s[0].strip().lower():
            print(f"  [FAIL] '{d['solvent']}' vs Table S2 '{s[0]}'")
            fails += 1
    if not fails:
        print("  [PASS] all 37 solvents present in Table S2 order")

    print("\n2. Hansen parameters against Table S2")
    bad = 0
    for d, s in zip(dep, TABLE_S2):
        for col, val in (("dD_S2_MPa05", s[1]), ("dP_S2_MPa05", s[2]), ("dH_S2_MPa05", s[3])):
            if abs(float(d[col]) - val) > 1e-9:
                print(f"  [FAIL] {d['solvent']} {col}: deposited {d[col]}, Table S2 {val}")
                bad += 1
    fails += bad
    if not bad:
        print(f"  [PASS] {3 * len(dep)}/{3 * len(dep)} values match exactly")

    print("\n3. Ra against the source's own Equation 1")
    water = (TABLE_S2[0][1], TABLE_S2[0][2], TABLE_S2[0][3])
    bad = 0
    upstream = []
    for d, s in zip(dep, TABLE_S2):
        eq1 = ra_from_equation_1(s[1], s[2], s[3], water)
        if abs(round(eq1, 1) - float(d["Ra_from_water_S2"])) > 1e-9:
            print(f"  [FAIL] {d['solvent']}: deposited {d['Ra_from_water_S2']}, Eq.1 {eq1:.4f}")
            bad += 1
        if abs(round(eq1, 1) - s[4]) > 1e-9:
            upstream.append((d["solvent"], eq1, s[4]))
    fails += bad
    if not bad:
        print(f"  [PASS] {len(dep)}/{len(dep)} deposited Ra values reproduce Equation 1")
    if upstream:
        print(f"\n  Upstream note: {len(upstream)} rows of the printed Table S2 do not follow")
        print("  its own Equation 1 (each 0.1 high). The deposited column is correct.")
        for name, eq1, printed in upstream:
            print(f"    {name:22s} Eq.1 = {eq1:8.4f}   Table S2 prints {printed}")

    print("\n4. Columns the source does not supply (curated from other sources, not auditable here)")
    for c in NOT_IN_SOURCE:
        print(f"    {c}")
    tmo = next(r for r in dep if r["solvent"] == "TMO")
    if tmo.get("identity_note"):
        print("  TMO: CAS and MW corrected; Vm and permittivity withheld (see identity_note and missing_values.csv).")

    print(f"\n{'AUDIT PASSED' if fails == 0 else 'AUDIT FAILED'}  ({fails} discrepancies)")
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
