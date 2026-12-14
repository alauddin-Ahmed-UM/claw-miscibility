#!/usr/bin/env python3
"""
assert_reported_values.py -- fail if any reported benchmark number does not reproduce.

verify.sh recomputes the graph counts; this script does the same for the descriptor benchmark. It
catches two kinds of error: a figure drawn under a different cross-validation protocol from the one
its caption describes, and a run under library versions other than those pinned in
requirements.txt, which shifts the fitted models in the third decimal.

Every value asserted below appears in the manuscript or the Supporting Information. If any value
differs, the script exits non-zero and names it. The tolerance is 0.0005, half of the last reported
digit.

The installed package versions are compared with requirements.txt and reported. A mismatch is a
warning, not a failure: the values either reproduce or they do not, and the version report helps to
diagnose a failure.
"""
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import descriptor_model_benchmark as B  # noqa: E402

D = os.path.join(HERE, "..", "data", "02_solvents")
MATRIX = os.path.join(D, "solvent_miscibility_matrix.csv")
PROPS = os.path.join(D, "solvent_properties.csv")
TOL = 5e-4

PINNED = {"numpy": "2.0.2", "pandas": "2.3.3", "scikit_learn": "1.6.1"}

# Leave-one-component-out, pooled over held-out solvents (SI Table S7). Included because
# pairwise CV cannot detect component leakage and these are the generalisation figures.
LOSO = [("1D dielectric (ln eps)", 0.794, 0.507), ("1D H-bonding (dH)", 0.889, 0.573),
        ("2D ln eps + Vm", 0.725, 0.499), ("2D ln eps + dH", 0.934, 0.606),
        ("3D Hansen (dD,dP,dH)", 0.940, 0.604)]

# (protocol, model, AUC, AP) -- as printed in SI Tables S4, S5 and S6.
MAXIMAL = [
    ("Hildebrand delta", 0.937, 0.650), ("ln eps", 0.834, 0.525),
    ("1D dielectric (ln eps)", 0.834, 0.551), ("1D H-bonding (dH)", 0.901, 0.618),
    ("2D ln eps + Vm", 0.808, 0.570), ("2D ln eps + dH", 0.951, 0.692),
    ("3D Hansen (dD,dP,dH)", 0.959, 0.687),
]
COMMON = [
    ("Hildebrand delta", 0.944, 0.664), ("ln eps", 0.815, 0.506),
    ("1D dielectric (ln eps)", 0.815, 0.540), ("1D H-bonding (dH)", 0.898, 0.640),
    ("2D ln eps + Vm", 0.808, 0.570), ("2D ln eps + dH", 0.943, 0.665),
    ("3D Hansen (dD,dP,dH)", 0.956, 0.691),
]
CLASS_HOLDOUT = [
    ("1D dielectric (ln eps)", 0.815, 0.106), ("1D H-bonding (dH)", 0.899, 0.059),
    ("2D ln eps + Vm", 0.802, 0.100), ("2D ln eps + dH", 0.956, 0.029),
    ("3D Hansen (dD,dP,dH)", 0.962, 0.021),
]
KMEANS_HOLDOUT = [
    ("1D dielectric (ln eps)", 0.778), ("1D H-bonding (dH)", 0.886),
    ("2D ln eps + Vm", 0.753), ("2D ln eps + dH", 0.873),
    ("3D Hansen (dD,dP,dH)", 0.879),
]
POPULATIONS = {  # maximal complete case: (solvents, pairs)
    "Hildebrand delta": (37, 651), "1D H-bonding (dH)": (37, 651),
    "3D Hansen (dD,dP,dH)": (37, 651), "1D dielectric (ln eps)": (35, 581),
    "ln eps": (35, 581), "2D ln eps + dH": (35, 581), "2D ln eps + Vm": (32, 486),
}
FIG3 = {"hildebrand_AUC": 0.937, "hansen_AUC": 0.959,
        "population": "maximal complete case, 37 solvents / 651 pairs"}

fails = []


def near(a, b, what):
    if abs(float(a) - float(b)) > TOL:
        fails.append(f"{what}: reported {b}, reproduced {a:.4f}")


def main():
    env = B.environment()
    print(f"  python {env['python']}  numpy {env['numpy']}  "
          f"pandas {env['pandas']}  scikit-learn {env['scikit_learn']}")
    drift = [k for k, v in PINNED.items() if env.get(k) != v]
    if drift:
        print(f"  WARNING: {', '.join(drift)} differ from requirements.txt "
              f"({', '.join(PINNED[k] for k in drift)}). Reported values were produced "
              f"under the pinned versions.")

    for common, table, label in ((False, MAXIMAL, "maximal"), (True, COMMON, "common")):
        r = B.run(MATRIX, PROPS, folds=5, repeats=20, n_families=6, common=common)
        for name, auc, ap in table:
            got = (r["secondary_random_pair_cv"].get(name)
                   or r["scalar_closeness_rules"].get(name))
            a = got["AUC"]["mean"] if isinstance(got["AUC"], dict) else got["AUC"]
            p = (got["immiscible_AP"]["mean"] if isinstance(got["immiscible_AP"], dict)
                 else got["immiscible_AP"])
            near(a, auc, f"{label} / {name} AUC")
            near(p, ap, f"{label} / {name} AP")
        if not common:
            for name, (ns, npair) in POPULATIONS.items():
                pop = r["population"][name]
                if (pop["n_solvents"], pop["n_pairs"]) != (ns, npair):
                    fails.append(f"population / {name}: reported {ns} solvents / {npair} pairs, "
                                 f"reproduced {pop['n_solvents']} / {pop['n_pairs']}")
            for name, auc, ci in CLASS_HOLDOUT:
                d = r["primary_leave_one_family_out"][name]["AUC"]
                near(d["mean"], auc, f"chemical-class holdout / {name} AUC")
                near(d["ci95"], ci, f"chemical-class holdout / {name} CI95")

    for name, auc, ap in LOSO:
        d = r["leave_one_component_out"][name]
        near(d["pooled_AUC"], auc, f"leave-one-component-out / {name} pooled AUC")
        near(d["pooled_immiscible_AP"], ap, f"leave-one-component-out / {name} pooled AP")

    rk = B.run(MATRIX, PROPS, folds=5, repeats=20, n_families=6, split="kmeans")
    for name, auc in KMEANS_HOLDOUT:
        near(rk["primary_leave_one_family_out"][name]["AUC"]["mean"], auc,
             f"k-means holdout sensitivity / {name} AUC")

    print(f"  Fig. 3 population: {FIG3['population']}; "
          f"Hildebrand {FIG3['hildebrand_AUC']}, Hansen {FIG3['hansen_AUC']}")

    if fails:
        print(f"\n  {len(fails)} value(s) did not reproduce:")
        for f in fails:
            print(f"    {f}")
        return 1
    n = (2 * (len(MAXIMAL) + len(COMMON)) + len(POPULATIONS) + 2 * len(CLASS_HOLDOUT)
         + len(KMEANS_HOLDOUT) + 2 * len(LOSO))
    print(f"  all {n} reported benchmark values reproduce within {TOL}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
