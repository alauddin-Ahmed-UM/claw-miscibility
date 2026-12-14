#!/usr/bin/env bash
# verify.sh -- re-derive the reported census, witness and benchmark values from the data in this package.
# Usage: bash verify.sh          (a few minutes; no network required)
#        bash verify.sh --full   (also regenerates the null-model, hub-coverage and bipartiteness
#                                 tables and the figures; about 10 minutes with all five relations)
# The claw screeners use the Python standard library; the benchmark and method checks, and
# --full, need the pinned packages in requirements.txt.
set -u
cd "$(dirname "$0")"
FULL=0; [ "${1:-}" = "--full" ] && FULL=1   # --full also regenerates the structural tables and the figures
PASS=0; FAIL=0; SKIP=0
ok(){ printf '  [PASS] %s\n' "$1"; PASS=$((PASS+1)); }
bad(){ printf '  [FAIL] %s\n' "$1"; FAIL=$((FAIL+1)); }
skip(){ printf '  [SKIP] %s\n' "$1"; SKIP=$((SKIP+1)); }
# The polymer and ionic-liquid files are withheld from the public release (upstream terms; see
# README.md). Checks that need them are skipped, not failed, when the files are absent.
HAVE_POLY=0; [ -f data/03_polymer_blends/edges_corpus.csv ] && HAVE_POLY=1
HAVE_IL=0;   [ -f data/05_ionic_liquids/il_miscibility_provenance.csv ] && HAVE_IL=1
export HAVE_POLY HAVE_IL

printf '\n== Binary alloys: expect 2,305 claws / 195 triples / 44 elements ==\n'
( cd code && python3 alloy_clawscreen.py ../data/01_alloys/alloy_miscibility_provenance.csv ) > /tmp/a.out 2>&1
grep -q "2305 claws / 195 triples" /tmp/a.out && ok "alloys 2,305 / 195" || bad "alloys not reproduced"

printf '\n== Molecular solvents: expect 37 / 592-59-15 / 55 claws / 8 triples ==\n'
( cd code && python3 solvent_clawscreen.py ../data/02_solvents/solvent_miscibility_matrix.csv --summary ) > /tmp/s.out 2>&1
grep -q "Induced claws:      55" /tmp/s.out && ok "solvents 55 claws" || bad "solvents 55 not reproduced"
grep -q "Distinct triples:   8" /tmp/s.out && ok "solvents 8 triples" || bad "solvents 8 not reproduced"
grep -q "Miscible edges:     592" /tmp/s.out && ok "solvents 592/59/15" || bad "solvents label counts differ"

printf '\n== Aqueous multiphase: expect 1,013 / 1,484 / 1,797; 122 water-hub; cliques 122 / 87 / 33 / 5 ==\n'
( cd code && python3 amps_clawscreen.py ../data/04_aqueous_multiphase/amps_miscibility_provenance.csv ) > /tmp/m.out 2>&1
grep -q "exclude             : 1013" /tmp/m.out && ok "AMPS 1,013 (exclude)" || bad "AMPS 1,013 not reproduced"
grep -q "water hub): 122"            /tmp/m.out && ok "AMPS 122 water-hub"  || bad "AMPS 122 not reproduced"
grep -q "clique size: 6"             /tmp/m.out && ok "AMPS max clique 6"   || bad "AMPS clique not reproduced"
grep -q "cliques by size: 3:122 4:87 5:33 6:5 " /tmp/m.out \
  && grep -q "Distinct maximum cliques of size 6: 5" /tmp/m.out \
  && ok "AMPS clique census 122 / 87 / 33 / 5 (source SI Tables S3-S6)" || bad "AMPS clique census not reproduced"

printf '\n== Largest certified stars (SI Table S22) ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 largest_induced_star.py ) > /tmp/star.out 2>&1
python3 - <<'PYEOF' > /tmp/starchk.out 2>&1
want = [
  "Binary alloys, grounded tier: claws=2305 triangles=195 largest_certified_star=K1,4 hubs_reaching_it=24/44 certified_K1,4_count=154",
  "Binary alloys, tiers A+B (admitting phase-diagram vs HTFP disagreements): claws=3097 triangles=235 largest_certified_star=K1,5 hubs_reaching_it=11/44 certified_K1,5_count=73",
  "Binary alloys, all classified: claws=3340 triangles=241 largest_certified_star=K1,5 hubs_reaching_it=11/44 certified_K1,5_count=74",
  "Binary alloys, TM-TM grounded: claws=175 triangles=31 largest_certified_star=K1,4 hubs_reaching_it=6/27 certified_K1,4_count=16",
  "Molecular solvents: claws=55 triangles=8 largest_certified_star=K1,3 hubs_reaching_it=24/37 certified_K1,3_count=55",
  "Aqueous multiphase: claws=1013 triangles=122 largest_certified_star=K1,6 hubs_reaching_it=5/34 certified_K1,6_count=14",
  "Aqueous cliques in I by size: {3: 122, 4: 87, 5: 33, 6: 5}; total size>=3: 247",
]
t = open("/tmp/star.out").read()
miss = [w for w in want if w not in t]
print("MATCH" if not miss else "MISMATCH " + repr(miss))
PYEOF
sed 's/^/  /' /tmp/star.out | grep -v "^    " | head -8
grep -q "^MATCH" /tmp/starchk.out && ok "largest certified stars and aqueous clique census reproduce" \
  || bad "largest certified stars did not reproduce (see /tmp/star.out)"

printf '\n== Reference graphs: claw enumeration on claw-free graphs (SI Table S21) ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 claw_negative_controls.py ) > /tmp/neg.out 2>&1
grep -q "all 10 reference graphs match the expected values" /tmp/neg.out \
  && grep -q "^production routines agree on all 10 graphs" /tmp/neg.out \
  && grep -q "mismatched row labels rejected; duplicate labels rejected" /tmp/neg.out \
  && ok "reference graphs: 1 claw in K1,3, 4 in K1,4, 0 in each claw-free graph; production readers and enumerators agree" \
  || bad "reference-graph controls failed (see /tmp/neg.out)"

printf '\n== Equation 16 on the solvent witness ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 fh_witness_check.py ) > /tmp/fh.out 2>&1
sed 's/^/  /' /tmp/fh.out | tail -2
grep -q "Vm 76.86 vs 85.10 mL/mol -> met" /tmp/fh.out \
  && grep -q "C >= 46.04 (set by Isopropanol-Glycerol) and C < 31.04 (set by Propylene carbonate-Glycerol)" /tmp/fh.out \
  && grep -q "^3. With the 293.15 K volumes: C >= 45.96 and C < 30.99 -> no C" /tmp/fh.out \
  && ok "necessary size ordering met (76.86 < 85.10 mL/mol); no prefactor reproduces the six pair labels" \
  || bad "Equation 16 witness check did not reproduce (see /tmp/fh.out)"

printf '\n== Ionic liquids (negative control): expect 1,871 / 14,915 / 1,191 edges / 2 triangles / 0 claws ==\n'
if [ "$HAVE_IL" -eq 1 ]; then
python3 - <<'PY'
import csv, json, sys
from collections import defaultdict
rows=list(csv.DictReader(open("data/05_ionic_liquids/il_miscibility_provenance.csv")))
imm=[r for r in rows if r["label_text"]=="immiscible"]
n=len({r["cmp_a_id"] for r in rows}|{r["cmp_b_id"] for r in rows})
adj=defaultdict(set)
for r in imm:
    a,b=r["cmp_a_id"],r["cmp_b_id"]; adj[a].add(b); adj[b].add(a)
tri=sum(1 for a in adj for b in adj[a] if b>a for c in (adj[a]&adj[b]) if c>b)
mis=defaultdict(set)
for r in rows:
    if r["label_text"]=="miscible":
        a,b=r["cmp_a_id"],r["cmp_b_id"]; mis[a].add(b); mis[b].add(a)
tris=[(a,b,c) for a in adj for b in adj[a] if b>a for c in (adj[a]&adj[b]) if c>b]
# every claw needs an incompatibility triangle of leaves and a hub compatible with all three
claws=sum(len(mis[a]&mis[b]&mis[c]) for a,b,c in tris)
stored=sum(len(v) for v in json.load(open("data/05_ionic_liquids/il_claws.json")).values())
print(f"  components={n} pairs={len(rows)} incompatible={len(imm)} triangles={tri} claws={claws} (stored {stored})")
sys.exit(0 if (n==1871 and len(rows)==14915 and len(imm)==1191 and tri==2 and claws==0 and stored==0) else 1)
PY
[ $? -eq 0 ] && ok "ionic liquids: verified null" || bad "ionic-liquid null not reproduced"
else
  skip "ionic-liquid relation: data/05_ionic_liquids/ is not in this release (see README.md)"
fi
( cd code && python3 ilthermo_claw_pipeline.py --selfcheck >/dev/null 2>&1 ) \
  && ok "ILThermo selfcheck (eutectic != liquid-liquid gap)" || bad "ILThermo selfcheck failed"

printf '\n== Polymer blends: expect 174 nodes / 277 pairs / 0 corpus-grounded claws ==\n'
if [ "$HAVE_POLY" -eq 1 ]; then
python3 - <<'PY'
import csv, sys
from itertools import combinations
from collections import defaultdict
rows=list(csv.DictReader(open("data/03_polymer_blends/edges_corpus.csv")))
nodes=len(list(csv.DictReader(open("data/03_polymer_blends/nodes.csv"))))
mis={frozenset((r["polymer_A_pid"],r["polymer_B_pid"])) for r in rows if r["label_text"]=="miscible"}
imm={frozenset((r["polymer_A_pid"],r["polymer_B_pid"])) for r in rows if r["label_text"]=="immiscible"}
adj=defaultdict(set)
for e in mis:
    a,b=tuple(e); adj[a].add(b); adj[b].add(a)
claws=sum(1 for h in adj for t in combinations(sorted(adj[h]),3)
          if all(frozenset(p) in imm for p in combinations(t,2)))
iadj=defaultdict(set)
for e in imm:
    a,b=tuple(e); iadj[a].add(b); iadj[b].add(a)
tri=sum(1 for a in iadj for b in iadj[a] if b>a for c in (iadj[a]&iadj[b]) if c>b)
print(f"  nodes={nodes} pairs={len(rows)} triangles={tri} corpus_claws={claws}")
sys.exit(0 if (nodes==174 and len(rows)==277 and claws==0 and tri==10) else 1)
PY
[ $? -eq 0 ] && ok "polymers: 0 corpus claws despite 10 triangles (hub failure)" || bad "polymer counts differ"
else
  skip "polymer relation: data/03_polymer_blends/ is not in this release (see README.md)"
fi

printf '\n== Solvent source fidelity (deposited vs SI Table S2) ==\n'
( cd code && python3 solvent_source_audit.py ) > /tmp/src.out 2>&1
grep -q "AUDIT PASSED" /tmp/src.out && ok "solvent descriptors match the primary source" \
  || bad "solvent source audit failed"

printf '\n== Method-detail checks (ontology, aggregation, leakage, coefficients) ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 check_method_details.py ) > /tmp/method.out 2>&1
sed 's/^/  /' /tmp/method.out | tail -9
grep -q "6 of 6 checks passed" /tmp/method.out && ok "method-detail checks pass" \
  || bad "a method-detail check failed (see /tmp/method.out)"
rm -rf code/__pycache__

printf '\n== Motif statistics, both denominators ==\n'
PYTHONDONTWRITEBYTECODE=1 python3 code/motif_statistics.py > /tmp/motif.out 2>&1
sed 's/^/  /' /tmp/motif.out | head -8
python3 - <<'PYEOF' > /tmp/motifchk.out 2>&1
import os, re
t = open("/tmp/motif.out").read()
want = {"Binary alloys": (195, "0.0296"), "Aqueous multiphase": (122, "0.0273"),
        "Molecular solvents": (8, "0.0011"), "Polymer blends": (10, "0.3704"),
        "Ionic liquids": (2, "0.0006")}
if os.environ.get("HAVE_POLY") != "1": want.pop("Polymer blends")
if os.environ.get("HAVE_IL") != "1": want.pop("Ionic liquids")
bad = []
for name, (tri, adj) in want.items():
    row = next((l for l in t.splitlines() if l.startswith(name)), "")
    if not row or str(tri) not in row.split() or not row.rstrip().endswith(adj):
        bad.append(name)
print("MATCH" if not bad else f"MISMATCH {bad}")
PYEOF
grep -q "^MATCH" /tmp/motifchk.out && ok "triangle counts and adjusted densities reproduce" \
  || bad "motif statistics did not reproduce (see /tmp/motif.out)"

printf '\n== Bipartiteness lower bounds: expect odd-cycle packings 17 / 5 / 28 / 6 / 2, each equal to the upper bound ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 bipartiteness_lower_bounds.py ) > /tmp/lb.out 2>&1
sed 's/^/  /' /tmp/lb.out
python3 - <<'PYEOF' > /tmp/lbchk.out 2>&1
import os
want = {"Binary alloys": 17, "Molecular solvents": 5, "Aqueous multiphase": 28,
        "Polymer blends": 6, "Ionic liquids": 2}
if os.environ.get("HAVE_POLY") != "1": want.pop("Polymer blends")
if os.environ.get("HAVE_IL") != "1": want.pop("Ionic liquids")
t = open("/tmp/lb.out").read().splitlines()
bad = [k for k, v in want.items()
       if not any(l.startswith(k) and l.split()[-4] == str(v) and l.split()[-1] == "exact(lb=ub)"
                  for l in t)]
print("MATCH" if not bad else f"MISMATCH {bad}")
PYEOF
grep -q "^MATCH" /tmp/lbchk.out && ok "bipartiteness lower bounds reproduce and meet the upper bounds (every index exact)" \
  || bad "bipartiteness lower bounds did not reproduce (see /tmp/lb.out)"

printf '\n== Fig. 2 edge audit: 18 drawn classifications against the deposited records ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 audit_fig2_edges.py ) > /tmp/fig2.out 2>&1
sed 's/^/  /' /tmp/fig2.out
grep -q "^18/18 drawn classifications agree" /tmp/fig2.out && ok "Fig. 2: 18/18 edges agree with the deposit" \
  || bad "Fig. 2 edge audit failed (see /tmp/fig2.out)"
grep -q "^18/18 checked against the original source cell" /tmp/fig2.out && ok "Fig. 2: 18/18 cells agree with the original sources" \
  || bad "Fig. 2 source-cell record incomplete (see /tmp/fig2.out)"

printf '\n== Reported benchmark values reproduce ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 assert_reported_values.py ) > /tmp/vals.out 2>&1
rm -rf code/__pycache__
sed 's/^/  /' /tmp/vals.out
grep -q "reproduce within" /tmp/vals.out && ok "every reported AUC, AP and population reproduces" \
  || bad "reported benchmark values did not reproduce (see /tmp/vals.out)"

printf '\n== Chemical-class assignment matches the deposited table ==\n'
PYTHONDONTWRITEBYTECODE=1 python3 - <<'PYEOF' > /tmp/cls.out 2>&1
import csv, sys
sys.path.insert(0, "code")
import descriptor_model_benchmark as B
dep = {r["solvent"]: r["chemical_class"] for r in
       csv.DictReader(open("data/02_solvents/solvent_chemical_classes.csv"))}
code = {s: name for name, names in B.CHEMICAL_CLASSES.items() for s in names}
print("MATCH" if dep == code else f"MISMATCH {set(dep.items()) ^ set(code.items())}")
PYEOF
grep -q "^MATCH" /tmp/cls.out && ok "solvent chemical classes match the deposited table" \
  || bad "chemical-class table and code disagree"

if [ "$FULL" -eq 1 ]; then
printf '\n== Full mode: structural tables regenerated and compared with the deposit (SI Tables S15-S17) ==\n'
rm -rf /tmp/structural_emit && mkdir -p /tmp/structural_emit
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 structural_statistics.py --emit /tmp/structural_emit ) > /tmp/struct.out 2>&1
python3 - <<'PYEOF' > /tmp/structchk.out 2>&1
import csv, os
HAVE_POLY, HAVE_IL = os.environ["HAVE_POLY"] == "1", os.environ["HAVE_IL"] == "1"
bad = []
for fn in ("structural_null_model.csv", "structural_hub_coverage.csv", "structural_bipartiteness.csv"):
    dep = {r["relation"]: r for r in csv.DictReader(open("data/" + fn, encoding="utf-8"))}
    new = list(csv.DictReader(open("/tmp/structural_emit/" + fn, encoding="utf-8")))
    want = {k for k in dep if not (k.startswith("Polymer") and not HAVE_POLY)
            and not (k.startswith("Ionic") and not HAVE_IL)}
    if {r["relation"] for r in new} != want or len(new) != len(want):
        bad.append(fn + ": relations " + repr(sorted(r["relation"] for r in new)))
    for r in new:
        if dep.get(r["relation"]) != r:
            bad.append(fn + ":" + r["relation"])
print("MATCH" if not bad else "MISMATCH " + repr(bad))
PYEOF
grep -q "^MATCH" /tmp/structchk.out && ok "null model, hub coverage and bipartiteness tables regenerate exactly" \
  || bad "structural tables did not regenerate (see /tmp/struct.out, /tmp/structchk.out)"
printf '\n== Full mode: figures regenerated; make_figures.py stops if an asserted census, witness or benchmark summary departs ==\n'
( cd code && PYTHONDONTWRITEBYTECODE=1 python3 make_figures.py ) > /tmp/figs.out 2>&1 \
  && ok "figures regenerate; their asserted census, witness and benchmark summaries match" \
  || bad "figure regeneration failed (see /tmp/figs.out)"
rm -rf code/__pycache__
fi

printf '\n=====================================\nPASS: %d   FAIL: %d   SKIP: %d\n' "$PASS" "$FAIL" "$SKIP"
[ "$SKIP" -gt 0 ] && printf 'Skipped checks need the polymer and ionic-liquid tables, which are withheld from the public release (see README.md).\n'
[ "$FAIL" -eq 0 ] && { printf 'ALL CHECKS PASSED.\n'; exit 0; } || { printf 'FAILURES PRESENT.\n'; exit 1; }
