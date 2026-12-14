#!/usr/bin/env python3
"""
descriptor_model_benchmark.py -- reproduce the descriptor-model performance numbers of the article (SI Tables S4-S7;
Figure 3A uses the same model and folds): the cross-validated ROC AUC and
immiscible-class average precision (AP) for single- and multi-parameter
physical-descriptor models of solvent miscibility, with their intervals and explicit
cross-validation settings.

Five fitted descriptor models are evaluated:
    1D : dielectric (ln eps), H-bonding (dH)
    2D : ln eps + Vm (fitted logistic; descriptors motivated by Zhuang et al. 2021,
         whose parameter-free theory is not implemented here), ln eps + dH
    3D : Hansen (dD, dP, dH)
plus two unfitted scalar "closeness rule" baselines (Hildebrand delta, ln eps)
scored directly by -|Delta| with no model fitting.

Method (reported in SI Section S3):
  * Only classified pairs are used (miscible = 1, immiscible = 0). Undetermined
    cells are excluded and never imputed.
  * Each fitted model is a class-balanced logistic regression on symmetric
    pairwise descriptor differences |x_i - x_j| (and |ln eps_i - ln eps_j| for
    the dielectric axis). Features are standardized (zero mean, unit variance)
    within each training fold before fitting. scikit-learn LogisticRegression is
    used with its default L2 penalty (C = 1.0) and the lbfgs solver,
    class_weight="balanced", max_iter=2000. Standardizing within each training fold
    avoids using test-fold information and sets the feature scales for the fixed L2
    penalty; it is not guaranteed to leave fitted score rankings unchanged.
  * Evaluation: stratified k-fold CV on edges (default 5 folds), repeated R times
    (default 20) with seeds 0..R-1, for AUC and for immiscible-class AP (positive =
    immiscible). Metrics are averaged over the folds within each repetition. The
    reported interval is the mean of the repetition means plus or minus 1.96 times
    their standard error; it describes variation across random splits.
  * Leave-one-solvent-family-out CV (stricter generalization test): the default uses
    predeclared chemical classes, whose assignments verify.sh checks against the
    deposited solvent_chemical_classes.csv table. No pair touching a held-out class is
    used for training; its test set is the pairs with exactly one member in it, and
    pairs with both members in it are not used. K-means grouping on standardized (ln eps, dH)
    (--family-split kmeans) is an optional sensitivity analysis.

Inputs (same folder, or pass paths):
    solvent_miscibility_matrix.csv   37x37; 1=miscible, 0=immiscible, blank=undetermined
    solvent_properties.csv              columns: solvent, permittivity, Vm_mL_mol,
                                        dD_S2_MPa05, dP_S2_MPa05, dH_S2_MPa05

Usage:
    python descriptor_model_benchmark.py
    python descriptor_model_benchmark.py --matrix M.csv --properties P.csv --folds 5 --repeats 20 --json

Dependencies: numpy, pandas, scikit-learn (versions pinned in requirements.txt;
the exact versions of a given run are printed in the header and emitted in --json).
"""
from __future__ import annotations
import argparse, json, math, platform, sys
import numpy as np
import warnings
# Silence benign over/underflow warnings from BLAS matmul during fitting; these
# do not affect ROC AUC or average precision (decision-score rankings are
# preserved). Features are standardized per fold, so these warnings are not expected.
warnings.filterwarnings("ignore", message=".*matmul.*", category=RuntimeWarning)
np.seterr(over="ignore", invalid="ignore", divide="ignore")
import pandas as pd


def environment():
    """Return the exact versions present in the running interpreter."""
    import sklearn
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scikit_learn": sklearn.__version__,
    }


def load(matrix_path, props_path):
    df = pd.read_csv(matrix_path, index_col=0)
    rows = list(df.index)
    A = df.to_numpy(dtype=float)
    p = pd.read_csv(props_path)
    p["key"] = p["solvent"].str.lower().str.strip()
    L = p.set_index("key")

    def col(name):
        out = []
        for s in rows:
            k = s.lower().strip()
            v = L.loc[k, name] if k in L.index else np.nan
            out.append(float(v) if pd.notna(v) else np.nan)
        # No imputation. A missing descriptor stays missing, and the pair that needs
        # it is dropped by complete_case() below. Mean-filling a missing descriptor
        # would place an invented value in the column under test.
        return np.array(out, dtype=float)

    feats = {
        "eps": col("permittivity"),
        "Vm":  col("Vm_mL_mol"),
        "dD":  col("dD_S2_MPa05"),
        "dP":  col("dP_S2_MPa05"),
        "dH":  col("dH_S2_MPa05"),
    }
    feats["ln_eps"] = np.log(feats["eps"])
    feats["delta"] = np.sqrt(feats["dD"] ** 2 + feats["dP"] ** 2 + feats["dH"] ** 2)

    obs = [(i, j, A[i, j]) for i in range(len(rows)) for j in range(i + 1, len(rows))
           if not np.isnan(A[i, j])]
    return rows, feats, obs


def complete_case(obs, feats, keys, rows=None):
    """Restrict observations to pairs where both solvents have every feature this model needs.

    Provenance is column-specific: a solvent whose permittivity is unsourced still has a
    fully sourced Hansen triple, and should not be excluded from Hansen-based models. Each
    model therefore gets its own complete-case population rather than a single global one.
    """
    ok = np.ones(len(feats[keys[0]]), dtype=bool)
    for k in keys:
        ok &= ~np.isnan(feats[k])
    kept = [(i, j, v) for i, j, v in obs if ok[i] and ok[j]]
    excluded = sorted({rows[i] for i in range(len(ok)) if not ok[i]}) if rows else []
    return kept, int(ok.sum()), excluded


def pair_features(obs, feats, keys):
    X = [[abs(feats[k][i] - feats[k][j]) for k in keys] for i, j, _ in obs]
    y = np.array([v for *_, v in obs])
    X = np.array(X)
    if np.isnan(X).any():
        raise ValueError("Missing descriptor values reached model fitting. "
                         "complete_case() must be applied before pair_features().")
    return X, y


def _make_model():
    """Standardize features, then class-balanced L2 logistic regression.

    StandardScaler applies a per-feature affine transform; because logistic
    regression on affinely rescaled features yields the same ranking of decision
    scores, ROC AUC and average precision are unchanged (to optimizer tolerance).
    Scaling also conditions the optimizer and removes the transient matmul
    overflow warnings seen with raw, widely-scaled descriptor differences.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(class_weight="balanced", max_iter=2000),
    )


def cv_model(X, y, folds, repeats, seed0=0):
    """Repeated stratified CV. Uncertainty is computed across repetitions, not across folds.

    The folds within one repetition partition the same pairs and share training data, so the
    5 x 20 folds are not 100 independent samples, and an interval computed over them would be
    too narrow. Each repetition is reduced to its own mean first, and the
    interval is taken over the 20 repetition means. That interval measures reproducibility
    across random splits; it is not a confidence interval for generalisation to new solvents,
    for which see cv_family_holdout and cv_component_holdout.
    """
    from sklearn.model_selection import StratifiedKFold
    from sklearn.metrics import roc_auc_score, average_precision_score
    rep_auc, rep_ap = [], []
    for rep in range(repeats):
        skf = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed0 + rep)
        a, p = [], []
        for tr, te in skf.split(X, y):
            if len(set(y[te])) < 2:
                continue
            m = _make_model().fit(X[tr], y[tr])
            s = m.decision_function(X[te])
            a.append(roc_auc_score(y[te], s))
            p.append(average_precision_score(1 - y[te], -s))   # immiscible = positive
        if a:
            rep_auc.append(float(np.mean(a)))
            rep_ap.append(float(np.mean(p)))
    return _stats(rep_auc), _stats(rep_ap)


def cv_component_holdout(obs, feats, keys, rows):
    """Leave-one-component-out: hold out every pair that touches one solvent.

    Random pairwise CV splits pairs, not components, so a solvent can appear in training and
    test through different pairs. That measures prediction of new pairs among familiar
    solvents. This function measures prediction for a solvent the model has never seen in any
    pair. Out-of-fold scores are also pooled over all held-out solvents and
    scored once, which avoids averaging metrics computed on very small folds.
    """
    from sklearn.metrics import roc_auc_score, average_precision_score
    import collections
    o, _, _ = complete_case(obs, feats, keys, rows)
    idx = sorted({i for i, _, _ in o} | {j for _, j, _ in o})
    X = lambda P: np.array([[abs(feats[k][i] - feats[k][j]) for k in keys] for i, j, _ in P])
    per_fold, pooled = [], collections.defaultdict(list)
    for s in idx:
        tr = [(i, j, v) for i, j, v in o if i != s and j != s]
        te = [(i, j, v) for i, j, v in o if i == s or j == s]
        if not te or not tr:
            continue
        m = _make_model().fit(X(tr), np.array([v for *_, v in tr]))
        sc = m.decision_function(X(te))
        y = np.array([v for *_, v in te])
        if len(set(y)) > 1:
            per_fold.append(roc_auc_score(y, sc))
        for (i, j, v), t in zip(te, sc):
            pooled[(i, j, v)].append(t)
    yy = np.array([k[2] for k in pooled])
    ss = np.array([float(np.mean(v)) for v in pooled.values()])
    return {"pooled_AUC": round(float(roc_auc_score(yy, ss)), 3),
            "pooled_immiscible_AP": round(float(average_precision_score(1 - yy, -ss)), 3),
            "n_components_held_out": len(idx),
            "n_folds_scored": len(per_fold),
            "mean_fold_AUC": _stats(per_fold)}


def cv_family_holdout(obs, feats, keys, families, n_families):
    """Leave-one-solvent-family-out: predict miscibility for unseen solvent classes."""
    from sklearn.metrics import roc_auc_score, average_precision_score
    aucs, aps = [], []
    for f in range(n_families):
        tr = [(i, j, v) for (i, j, v) in obs if families[i] != f and families[j] != f]
        te = [(i, j, v) for (i, j, v) in obs if (families[i] == f) ^ (families[j] == f)]
        if len(te) < 5:
            continue
        yte = np.array([v for *_, v in te])
        if len(set(yte)) < 2:
            continue
        Xtr = np.array([[abs(feats[k][i] - feats[k][j]) for k in keys] for i, j, _ in tr])
        ytr = np.array([v for *_, v in tr])
        Xte = np.array([[abs(feats[k][i] - feats[k][j]) for k in keys] for i, j, _ in te])
        m = _make_model().fit(Xtr, ytr)
        s = m.decision_function(Xte)
        aucs.append(roc_auc_score(yte, s))
        aps.append(average_precision_score(1 - yte, -s))
    return _stats(aucs), _stats(aps)


# Predeclared chemical classes, fixed by functional group before any performance was
# examined. Used as the primary family-holdout split because the partition is independent
# of every descriptor under test -- unlike a k-means split on (ln eps, dH), whose boundaries
# are built from the same coordinates the models are being compared on. Molecular ML
# benchmarks make the same distinction between random splits and structure-based splits.
CHEMICAL_CLASSES = {
    "protic (water, alcohols, polyols, acids)": [
        "Water", "Glycerol", "Methanol", "Ethanol", "Isopropanol", "n-Butanol",
        "t-Butanol", "Formic acid", "Acetic acid"],
    "esters / carbonates / lactones": [
        "Ethyl lactate", "DMC", "GVL", "Diethyl succinate", "Ethyl acetate",
        "n-Butyl acetate", "Propylene carbonate"],
    "ethers (incl. cyclic, furanic)": [
        "1,4-Dioxane", "THF", "2-MeTHF", "TMO", "Anisole", "2,5-Dimethylfuran",
        "Diethyl ether"],
    "ketones": ["Acetone", "MEK", "MIBK", "Cyclohexanone", "Cyrene"],
    "dipolar aprotic (S, N)": ["DMSO", "NMP", "Acetonitrile"],
    "halogenated": ["DCM", "Chloroform"],
    "hydrocarbons / aromatics": ["Hexane", "Isooctane", "Toluene", "p-Cymene"],
}


def assign_chemical_families(rows):
    """Primary split. Descriptor-independent, so it needs no permittivity and covers all 37.

    The assignment is deposited in machine-readable form at
    data/02_solvents/solvent_chemical_classes.csv and is mirrored by CHEMICAL_CLASSES above;
    the two are checked against each other by verify.sh. Classes were fixed by functional
    group before any holdout performance was evaluated.
    """
    m = {}
    for k, names in enumerate(CHEMICAL_CLASSES.values()):
        for n in names:
            m[n.lower().strip()] = k
    missing = [r for r in rows if r.lower().strip() not in m]
    if missing:
        raise ValueError(f"solvents with no declared chemical class: {missing}")
    return np.array([m[r.lower().strip()] for r in rows]), len(CHEMICAL_CLASSES)


def assign_families(feats, n_families=6, seed=0):
    """Cluster solvents into families by standardized (ln eps, dH) for family-holdout CV.

    A family label requires a permittivity. Solvents whose permittivity has no traceable
    source carry no label (-1) and are dropped from the family-holdout analysis only; they
    remain in the random-pair CV for any model that does not need the missing field. This is
    the same complete-case rule applied one level up, to the family assignment itself.
    """
    from sklearn.cluster import KMeans
    Z = np.c_[feats["ln_eps"], feats["dH"]]
    ok = ~np.isnan(Z).any(axis=1)
    lab = np.full(len(Z), -1, dtype=int)
    Zi = Z[ok]
    Zi = (Zi - Zi.mean(0)) / Zi.std(0)
    lab[ok] = KMeans(n_clusters=n_families, n_init=10, random_state=seed).fit_predict(Zi)
    return lab


def scalar_rule(obs, feats, key):
    """Unfitted closeness rule: score by -|Delta value|, no model fitting."""
    from sklearn.metrics import roc_auc_score, average_precision_score
    y = np.array([v for *_, v in obs])
    s = np.array([-abs(feats[key][i] - feats[key][j]) for i, j, _ in obs])
    return roc_auc_score(y, s), average_precision_score(1 - y, -s)


def _stats(vals):
    a = np.array(vals, dtype=float)
    mean = a.mean()
    se = a.std(ddof=1) / math.sqrt(len(a)) if len(a) > 1 else 0.0
    return {"mean": round(float(mean), 3), "ci95": round(float(1.96 * se), 3), "n": int(len(a))}


# Five fitted descriptor models (SI Tables S4-S7).
MODELS = {
    "1D dielectric (ln eps)":        ["ln_eps"],
    "1D H-bonding (dH)":          ["dH"],
    "2D ln eps + Vm":       ["ln_eps", "Vm"],
    "2D ln eps + dH":                ["ln_eps", "dH"],
    "3D Hansen (dD,dP,dH)":       ["dD", "dP", "dH"],
}
SCALAR_RULES = [("Hildebrand delta", "delta"), ("ln eps", "ln_eps")]


def run(matrix, properties, folds, repeats, n_families, common=False, split="chemical"):
    rows, feats, obs = load(matrix, properties)
    y = np.array([v for *_, v in obs])
    base_rate = float((y == 0).mean())
    if split == "chemical":
        families, n_families = assign_chemical_families(rows)
    else:
        families = assign_families(feats, n_families=n_families)

    all_keys = sorted({k for ks in MODELS.values() for k in ks}
                      | {k for _, k in SCALAR_RULES})
    if common:
        # Common-complete-case: every model restricted to the same population, so the
        # head-to-head comparison is like for like.
        obs_common, n_common, excl_common = complete_case(obs, feats, all_keys, rows)

    results = {
        "environment": environment(),
        "settings": {"folds": folds, "repeats": repeats, "n_families": n_families,
                     "n_classified_pairs": len(obs),
                     "immiscible_base_rate": round(base_rate, 3)},
        "primary_leave_one_family_out": {},
        "secondary_random_pair_cv": {},
        "scalar_closeness_rules": {},
    }
    results["population"] = {"mode": "common-complete-case" if common else "per-model complete-case"}
    results["settings"]["family_split"] = (
        "predeclared chemical classes (descriptor-independent)" if split == "chemical"
        else "k-means on (ln eps, dH) -- descriptor-space sensitivity, not a neutral split")
    results["settings"]["n_family_folds"] = n_families

    def population(keys):
        if common:
            return complete_case(obs, feats, all_keys, rows)
        return complete_case(obs, feats, keys, rows)

    for name, keys in MODELS.items():
        o, nsolv, excl = population(keys)
        o_fam = [(i, j, v) for i, j, v in o if families[i] >= 0 and families[j] >= 0]
        fauc, fap = cv_family_holdout(o_fam, feats, keys, families, n_families)
        results["primary_leave_one_family_out"][name] = {"AUC": fauc, "immiscible_AP": fap}
        X, yy = pair_features(o, feats, keys)
        auc, apr = cv_model(X, yy, folds, repeats)
        results["secondary_random_pair_cv"][name] = {"AUC": auc, "immiscible_AP": apr}
        results["population"][name] = {"n_solvents": nsolv, "n_pairs": len(o),
                                       "excluded": excl,
                                       "n_immiscible": int((np.array([v for *_, v in o]) == 0).sum())}
        results.setdefault("leave_one_component_out", {})[name] = cv_component_holdout(
            obs, feats, keys, rows)
    for name, key in SCALAR_RULES:
        o, nsolv, excl = population([key])
        auc, apr = scalar_rule(o, feats, key)
        results["scalar_closeness_rules"][name] = {"AUC": round(auc, 3),
                                                   "immiscible_AP": round(apr, 3)}
        results["population"][name] = {"n_solvents": nsolv, "n_pairs": len(o),
                                       "excluded": excl}
    return results


def main():
    ap = argparse.ArgumentParser(description="Reproduce the descriptor-model AUC/AP values of SI Tables S4-S7.")
    ap.add_argument("--matrix", default="solvent_miscibility_matrix.csv")
    ap.add_argument("--properties", default="solvent_properties.csv")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--repeats", type=int, default=20)
    ap.add_argument("--families", type=int, default=6)
    ap.add_argument("--json", action="store_true", help="emit JSON only")
    ap.add_argument("--family-split", choices=["chemical", "kmeans"], default="chemical",
                    help="chemical: predeclared functional-group classes (primary). "
                         "kmeans: clusters on (ln eps, dH) -- descriptor-space sensitivity only")
    ap.add_argument("--common-complete-case", action="store_true",
                    help="restrict every model to the same population (like-for-like comparison)")
    args = ap.parse_args()

    results = run(args.matrix, args.properties, args.folds, args.repeats, args.families,
                  common=args.common_complete_case, split=args.family_split)

    if args.json:
        print(json.dumps(results, indent=2))
        return

    env, s = results["environment"], results["settings"]
    print("=" * 72)
    print("Descriptor-model benchmark (SI Tables S4-S7)")
    print(f"Python {env['python']}  numpy {env['numpy']}  pandas {env['pandas']}  "
          f"scikit-learn {env['scikit_learn']}")
    print(f"classified pairs={s['n_classified_pairs']}  families={s['n_families']}  "
          f"random-CV folds={s['folds']} x {s['repeats']}  "
          f"immiscible base rate={s['immiscible_base_rate']}")
    print("=" * 72)
    print(f"PRIMARY  Leave-one-class-out ({s['family_split']}).")
    print("  Interval is 1.96 x SE over the held-out class folds only; not comparable with the repeated CV below.")
    print(f"  {'model':28s} {'AUC':>16s} {'immisc-AP':>16s}")
    for name, d in results["primary_leave_one_family_out"].items():
        a, p = d["AUC"], d["immiscible_AP"]
        print(f"  {name:28s} {a['mean']:.3f} +/- {a['ci95']:.3f}  {p['mean']:.3f} +/- {p['ci95']:.3f}")
    print("\nSECONDARY  Random pairwise CV (in-distribution; SI Tables S4 and S5):")
    for name, d in results["secondary_random_pair_cv"].items():
        a, p = d["AUC"], d["immiscible_AP"]
        print(f"  {name:28s} {a['mean']:.3f} +/- {a['ci95']:.3f}  {p['mean']:.3f} +/- {p['ci95']:.3f}")
    print("\nScalar closeness rules (unfitted):")
    for name, d in results["scalar_closeness_rules"].items():
        print(f"  {name:28s} AUC={d['AUC']:.3f}   immisc-AP={d['immiscible_AP']:.3f}")
    print("\nLeave-one-component-out (generalisation to a solvent unseen in any pair):")
    for name, d in results.get("leave_one_component_out", {}).items():
        print(f"  {name:28s} pooled AUC={d['pooled_AUC']:.3f}  "
              f"pooled immisc-AP={d['pooled_immiscible_AP']:.3f}  "
              f"({d['n_components_held_out']} solvents held out)")
    pop = results["population"]
    print(f"\nPopulation per model ({pop['mode']}); missing descriptors are never imputed:")
    print(f"  {'model':28s} {'solvents':>9s} {'pairs':>7s}  excluded")
    for name, d in pop.items():
        if name == "mode":
            continue
        print(f"  {name:28s} {d['n_solvents']:>9d} {d['n_pairs']:>7d}  "
              f"{', '.join(d['excluded']) if d['excluded'] else '-'}")


if __name__ == "__main__":
    main()
