"""Equation 16 (idealized Flory-Huggins model with a solubility-parameter chi) tested on the
solvent witness claw. Standard library only.

Usage: python3 code/fh_witness_check.py   (runs from any folder)

Equation 16 calls a pair compatible when |delta_A - delta_B| <= r_A + r_B, with each tolerance
set by molecular size, r_i = C * V_i**(-1/2) (V_i the molar volume; C = (RT/2)**(1/2) in the
model, left free here so that no temperature or reference volume is assumed). Used as a
decision rule for the six recorded pair labels of the four-component witness, it must satisfy
the three hub-leaf pairs and violate the three leaf-leaf pairs.

Inputs, held fixed: total solubility parameters reconstructed from the deposited Hansen
components (delta = (dD^2 + dP^2 + dH^2)^(1/2)), and the deposited molar-volume values. Three
of these volumes (isopropanol, n-hexane, glycerol) are CRC values whose edition is unresolved
(TRACED_EDITION_UNRESOLVED); the fourth (propylene carbonate) is a primary measurement at
298.15 K. Step 3 repeats the check with the 293.15 K values that the ledger derives from CRC
densities for all four. No measured chi enters.

1. Necessary size ordering. If the additive-tolerance model represents the claw, the hub's
   interval must strictly contain the interval of the middle leaf (leaves ordered by delta), so
   the hub's tolerance must exceed that leaf's; with r proportional to V**(-1/2), the hub must
   have the smaller molar volume. This is necessary, not sufficient, for fixed positions.
2. Direct check. Each hub-leaf pair gives a lower bound on C and each leaf-leaf pair an upper
   bound; Equation 16 reproduces the six labels for some C only if the largest lower bound is
   below the smallest upper bound.
3. Sensitivity to the volume basis: step 2 with the ledger's 293.15 K volumes.
"""
import csv
import math
import os
import re
from itertools import combinations

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "02_solvents")
HUB, LEAVES = "Isopropanol", ["Hexane", "Propylene carbonate", "Glycerol"]
NAMES = [HUB] + LEAVES

rows = {r["solvent"]: r for r in csv.DictReader(open(os.path.join(D, "solvent_properties.csv"), encoding="utf-8"))}

# the six labels are read from the deposited matrix, not assumed
M = list(csv.reader(open(os.path.join(D, "solvent_miscibility_matrix.csv"), encoding="utf-8")))
col = {h.lower(): k for k, h in enumerate(M[0])}
LAB = {r[0].lower(): r for r in M[1:]}


def label(a, b):
    v = LAB[a.lower()][col[b.lower()]]
    return {"1.0": "compatible", "0.0": "incompatible"}.get(v, "unclassified")


for leaf in LEAVES:
    assert label(HUB, leaf) == "compatible", (HUB, leaf, label(HUB, leaf))
for a, b in combinations(LEAVES, 2):
    assert label(a, b) == "incompatible", (a, b, label(a, b))

ledger = {r["solvent"]: r for r in csv.DictReader(open(os.path.join(D, "property_provenance.csv"), encoding="utf-8"))
          if r["field"] == "Vm_mL_mol"}


def delta(name):  # total solubility parameter from the deposited Hansen components, MPa^(1/2)
    r = rows[name]
    return math.sqrt(sum(float(r[k]) ** 2 for k in ("dD_S2_MPa05", "dP_S2_MPa05", "dH_S2_MPa05")))


VM = {n: float(rows[n]["Vm_mL_mol"]) for n in NAMES}                      # deposited values
VM293 = {n: float(re.search(r"([\d.]+) \(from CRC density at 20 C\)", ledger[n]["conflicting_value"]).group(1))
         for n in NAMES}
d = {n: delta(n) for n in NAMES}


def down(x):  # a lower bound is stated rounded down, so the printed bound is implied
    return f"{math.floor(x * 100) / 100:.2f}"


def up(x):  # an upper bound is stated rounded up
    return f"{math.ceil(x * 100) / 100:.2f}"


def bounds(V):
    s = {n: V[n] ** -0.5 for n in NAMES}
    lower = max((abs(d[HUB] - d[l]) / (s[HUB] + s[l]), l) for l in LEAVES)
    upper = min((abs(d[a] - d[b]) / (s[a] + s[b]), f"{a}-{b}") for a, b in combinations(LEAVES, 2))
    return lower, upper


print("solvent              delta (MPa^1/2)   Vm deposited   Vm 293.15 K   ledger status")
for n in NAMES:
    print(f"{n:20s} {d[n]:10.2f} {VM[n]:14.2f} {VM293[n]:13.2f}   {ledger[n]['status']}")
print("six recorded pair labels read from the matrix: hub-leaf compatible x3, leaf-leaf incompatible x3")

order = sorted(LEAVES, key=lambda n: d[n])
middle = order[1]
ok = VM[HUB] < VM[middle]
print(f"\n1. Necessary size ordering: the hub must be smaller than the middle leaf ({middle}): "
      f"Vm {VM[HUB]:.2f} vs {VM[middle]:.2f} mL/mol -> {'met' if ok else 'violated'}")

lower, upper = bounds(VM)
feasible = lower[0] < upper[0]
print(f"2. Direct check: C >= {down(lower[0])} (set by {HUB}-{lower[1]}) and C < {up(upper[0])} "
      f"(set by {upper[1]}), in MPa^(1/2) (mL/mol)^(1/2) -> "
      f"{'some C reproduces the six pair labels' if feasible else 'no C reproduces the six pair labels'}")

print(f"   exact bounds: C >= {lower[0]:.6f}, C < {upper[0]:.6f}")

lo3, up3 = bounds(VM293)
print(f"3. With the 293.15 K volumes: C >= {down(lo3[0])} and C < {up(up3[0])} -> "
      f"{'some C reproduces the six pair labels' if lo3[0] < up3[0] else 'no C reproduces the six pair labels'}")
print(f"   exact bounds: C >= {lo3[0]:.6f}, C < {up3[0]:.6f}")
