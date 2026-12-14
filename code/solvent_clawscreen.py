"""
solvent_clawscreen.py -- induced-claw (K1,3) screen of the molecular-solvent relation, with a
feasibility test for any candidate scalar descriptor on a given witness and a multidimensional check.

A certified claw excludes every fixed-threshold scalar rule |f(A) - f(B)| <= tau (README.md, Overview).

Usage (library)
----------------
    from solvent_clawscreen import MiscibilityGraph
    G = MiscibilityGraph.from_csv("solvent_miscibility_matrix.csv")   # 1/0/blank matrix
    report = G.find_claws()
    print(report.n_claws, report.leaf_triples)
    feas = G.scalar_feasible(hub="Isopropanol",
                             leaves=["Glycerol","Propylene Carbonate","Hexane"],
                             values={...})   # any scalar property dict

Usage (CLI)
-----------
    python3 solvent_clawscreen.py solvent_miscibility_matrix.csv
    python3 solvent_clawscreen.py solvent_miscibility_matrix.csv --properties props.csv --column permittivity

Python standard library only.
"""
from __future__ import annotations
import csv, math, json, itertools, argparse
from dataclasses import dataclass, asdict
from typing import Dict, List, Optional, Tuple


@dataclass
class ClawReport:
    n_claws: int
    leaf_triples: List[Tuple[str, ...]]
    triple_hub_counts: Dict[str, int]
    claws: List[Dict]                      # [{hub, leaves:[...]}, ...]
    n_solvents: int
    n_miscible: int
    n_immiscible: int
    n_undetermined: int

    def summary(self) -> str:
        lines = [
            f"Solvents:           {self.n_solvents}",
            f"Miscible edges:     {self.n_miscible}",
            f"Immiscible edges:   {self.n_immiscible}",
            f"Undetermined:       {self.n_undetermined}",
            f"Induced claws:      {self.n_claws}",
            f"Distinct triples:   {len(self.leaf_triples)}",
        ]
        if self.n_claws:
            lines.append("VERDICT: miscibility graph is not a unit interval graph;")
            lines.append("         no fixed-threshold scalar rule can reproduce all classified pairs.")
        else:
            lines.append("VERDICT: no induced claw found in the measured subgraph;")
            lines.append("         a scalar rule is not excluded by this test.")
        return "\n".join(lines)


class MiscibilityGraph:
    """
    Holds a three-state miscibility relation:
        1.0  = measured miscible      (edge)
        0.0  = measured immiscible    (non-edge, *known*)
        None = undetermined           (held out of claw logic)
    """
    def __init__(self, names: List[str], matrix: List[List[Optional[float]]]):
        self.names = names
        self.idx = {n: i for i, n in enumerate(names)}
        self.A = matrix
        n = len(names)
        if any(len(row) != n for row in matrix):
            raise ValueError("matrix must be square")

    # ---------- loading ----------
    @classmethod
    def from_csv(cls, path: str) -> "MiscibilityGraph":
        with open(path, newline="") as f:
            rows = list(csv.reader(f))
        header = rows[0][1:]
        names, mat = [], []
        for r in rows[1:]:
            names.append(r[0])
            vals = []
            for c in r[1:]:
                c = c.strip()
                if c == "" or c.lower() in ("nan", "na", "none"):
                    vals.append(None)
                else:
                    vals.append(float(c))
            mat.append(vals)
        # Each label must appear exactly once as a row and once as a column, and every row must
        # have one value per column. These checks come before any reordering, so a matrix with
        # matching duplicate labels is refused instead of being merged without warning.
        if (len(set(names)) != len(names) or len(set(header)) != len(header)
                or set(names) != set(header)):
            raise ValueError("CSV row labels must match the column labels one to one: "
                             f"duplicate rows {sorted({x for x in names if names.count(x) > 1})}, "
                             f"duplicate columns {sorted({x for x in header if header.count(x) > 1})}, "
                             f"rows-only {sorted(set(names) - set(header))}, "
                             f"columns-only {sorted(set(header) - set(names))}")
        if any(len(row) != len(header) for row in mat):
            raise ValueError("every matrix row must have one value per column")
        if names != header:
            # rows listed in a different order: reorder them to the column order
            pos = {nm: k for k, nm in enumerate(names)}
            mat = [mat[pos[nm]] for nm in header]
            names = list(header)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                if mat[i][j] != mat[j][i]:
                    raise ValueError(f"matrix is not symmetric at {names[i]} / {names[j]}")
        return cls(names, mat)

    # ---------- edge queries ----------
    def state(self, a: str, b: str) -> Optional[float]:
        return self.A[self.idx[a]][self.idx[b]]

    def miscible(self, a, b) -> bool:
        return self.state(a, b) == 1.0

    def immiscible(self, a, b) -> bool:
        return self.state(a, b) == 0.0

    # ---------- claw enumeration ----------
    def find_claws(self) -> ClawReport:
        names, n = self.names, len(self.names)
        nM = nI = nU = 0
        for i in range(n):
            for j in range(i + 1, n):
                s = self.A[i][j]
                if s == 1.0: nM += 1
                elif s == 0.0: nI += 1
                else: nU += 1
        claws = []
        for hub in names:
            nbrs = [o for o in names if o != hub and self.miscible(hub, o)]
            for trip in itertools.combinations(nbrs, 3):
                a, b, c = trip
                if (self.immiscible(a, b) and self.immiscible(a, c)
                        and self.immiscible(b, c)):
                    claws.append({"hub": hub, "leaves": sorted(trip)})
        triples = {}
        for cw in claws:
            key = tuple(cw["leaves"])
            triples[key] = triples.get(key, 0) + 1
        return ClawReport(
            n_claws=len(claws),
            leaf_triples=sorted(triples.keys(), key=lambda k: -triples[k]),
            triple_hub_counts={" / ".join(k): v for k, v in triples.items()},
            claws=claws, n_solvents=n,
            n_miscible=nM, n_immiscible=nI, n_undetermined=nU,
        )

    # ---------- scalar feasibility on a witness ----------
    def scalar_feasible(self, hub: str, leaves: List[str],
                        values: Dict[str, float]) -> Dict:
        """
        Given one scalar property value per solvent, is there ANY threshold tau
        reproducing this claw (hub miscible w/ all leaves; leaves mutually
        immiscible)?  Feasible iff max(hub-leaf gap) < min(leaf-leaf gap).
        """
        hub_gaps = [abs(values[hub] - values[l]) for l in leaves]
        leaf_gaps = [abs(values[a] - values[b])
                     for a, b in itertools.combinations(leaves, 2)]
        lo, hi = max(hub_gaps), min(leaf_gaps)
        return {
            "max_hub_leaf_gap": lo,
            "min_leaf_leaf_gap": hi,
            "feasible": lo < hi,
            "explanation": (f"need tau >= {lo:.3g} and tau < {hi:.3g} "
                            f"=> {'FEASIBLE' if lo < hi else 'IMPOSSIBLE: no scalar tau works'}"),
        }

    # ---------- multidimensional distance check ----------
    def vector_feasible(self, hub: str, leaves: List[str],
                        vectors: Dict[str, List[float]],
                        weights: Optional[List[float]] = None) -> Dict:
        """
        With a multi-D descriptor (e.g. Hansen dD,dP,dH), report hub-leaf and
        leaf-leaf Euclidean (optionally weighted) distances. A claw is
        representable in >=2D whenever the hub can be near all leaves while
        leaves stay mutually distant, which is possible in a plane but not on a line.
        """
        def dist(a, b):
            va, vb = vectors[a], vectors[b]
            w = weights or [1.0] * len(va)
            return math.sqrt(sum(wi * (x - y) ** 2 for wi, x, y in zip(w, va, vb)))
        hub_d = {l: dist(hub, l) for l in leaves}
        leaf_d = {f"{a}|{b}": dist(a, b)
                  for a, b in itertools.combinations(leaves, 2)}
        return {"hub_leaf_distances": hub_d, "leaf_leaf_distances": leaf_d,
                "note": "In >=2D the claw obstruction vanishes; distances need not be collinear."}


# ----------------------- simple programmatic API -----------------------
def screen(matrix_csv: str) -> dict:
    """One-call API: returns a JSON-serializable claw report for a matrix CSV."""
    g = MiscibilityGraph.from_csv(matrix_csv)
    rep = g.find_claws()
    return asdict(rep)


# ----------------------------- CLI -----------------------------
def _main():
    ap = argparse.ArgumentParser(description="Screen a miscibility matrix for scalar-model obstructions (induced claws).")
    ap.add_argument("matrix", help="CSV: first row/col = solvent names; cells 1/0/blank")
    ap.add_argument("--json", action="store_true", help="emit only machine-readable JSON (no human text)")
    ap.add_argument("--summary", action="store_true", help="emit only the human summary (default if no flag)")
    args = ap.parse_args()

    g = MiscibilityGraph.from_csv(args.matrix)
    rep = g.find_claws()

    if args.json:
        # JSON only: nothing else on stdout, so downstream parsing never needs to strip a header.
        print(json.dumps(asdict(rep), indent=2))
        return

    # default and --summary: human-readable
    print(rep.summary())
    if rep.n_claws:
        print("\nLeaf-triples (most hubs first):")
        for k, v in sorted(rep.triple_hub_counts.items(), key=lambda x: -x[1]):
            print(f"  {v:>3}  {k}")


if __name__ == "__main__":
    _main()
