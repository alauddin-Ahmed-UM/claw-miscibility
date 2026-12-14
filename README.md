# claw-miscibility

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25176609.svg)](https://doi.org/10.5281/zenodo.25176609)

Code and data for the article *A Graph-Theoretic Test Rules Out Fixed-Threshold Single-Scalar
Miscibility Descriptors*, by Alauddin Ahmed, Department of Mechanical Engineering, University of
Michigan, Ann Arbor, MI 48109, USA ([ORCID 0000-0003-4238-1561](https://orcid.org/0000-0003-4238-1561)).

## Overview

Many compatibility rules assign each component a single number *f* and call two components compatible
when |*f*(A) − *f*(B)| ≤ τ for one global threshold τ. Every rule of this form generates a unit interval
graph, and unit interval graphs contain no induced claw *K*<sub>1,3</sub> (Roberts, 1969). A certified
claw is a component compatible with three components that are pairwise incompatible, with all six pairs
classified. One certified claw in a recorded relation proves that no rule of this form reproduces the
relation, for any choice of *f* or τ. The test is one-directional: a relation without a claw may still
have no such representation.

The code screens recorded compatibility relations for certified claws and recomputes every census,
witness and benchmark value reported in the article.

## Reproducing the reported values

Requirements: Python 3.12 and the packages pinned in `requirements.txt`. The claw and triangle
enumerations use the Python standard library only.

```bash
python3 -m pip install -r requirements.txt
bash verify.sh
bash verify.sh --full
```

`verify.sh` recomputes each reported value from the data and compares it with the article: 20 PASS,
0 FAIL, 2 SKIP. `--full` also regenerates the null-model, hub-coverage and bipartiteness tables and
Figures 1–3 (a few minutes): 22 PASS, 0 FAIL, 2 SKIP. The two skipped checks need the polymer-blend and
ionic-liquid tables, which are not distributed. No check needs network access.

`cd code && python3 make_figures.py` writes Figures 1–3 to `figures/` as PDF, 600-dpi PNG and 600-dpi
TIFF; Figures 4 and 5 need the withheld tables.

## Results

| Relation | Components | Triangles in *I* | Certified claws | Largest certified star |
|---|---|---|---|---|
| Binary alloys (grounded tier) | 44 | 195 | 2,305 | *K*<sub>1,4</sub> |
| Aqueous multiphase systems | 34 | 122 | 1,013 | *K*<sub>1,6</sub> |
| Molecular solvents | 37 | 8 | 55 | *K*<sub>1,3</sub> |
| Polymer blends (corpus) | 174 | 10 | 0 | none |
| Ionic liquids (negative control) | 1,871 | 2 | 0 | none |

*I* is the incompatibility graph. Raw claw counts do not rank the relations: triangle density in *I*
spans seven orders of magnitude.

## Contents

```
verify.sh                         recomputes and checks the reported values
requirements.txt                  pinned package versions
CITATION.cff                      citation metadata
LICENSE                           MIT licence (code)
LICENSE-DATA                      CC BY 4.0 licence and upstream terms (data)

code/
  alloy_clawscreen.py             claw screen, binary alloys, by provenance tier
  solvent_clawscreen.py           claw screen, molecular solvents; tests proposed descriptor sets
  amps_clawscreen.py              claw screen and clique census, aqueous multiphase systems
  polymer_clawscreen.py           claw screen, polymer blends
  ilthermo_claw_pipeline.py       ionic-liquid relation from NIST ILThermo (--extract, --selfcheck)
  largest_induced_star.py         largest certified star K1,k of each relation
  claw_negative_controls.py       claw enumeration on ten reference graphs
  fh_witness_check.py             Equation 16 (idealized Flory-Huggins model) on the solvent witness
  motif_statistics.py             triangle densities on the full and the observation-adjusted denominator
  structural_statistics.py        rewiring null model, hub coverage, bipartiteness upper bounds
  bipartiteness_lower_bounds.py   odd-cycle packing lower bounds on the bipartiteness index
  descriptor_model_benchmark.py   solvent descriptor benchmark (AUC, average precision)
  check_method_details.py         pair-status, aggregation, leakage and coefficient checks
  assert_reported_values.py       compares every benchmark value with the reported value
  audit_fig2_edges.py             checks each pair drawn in Figure 2 against the records
  make_figures.py                 regenerates Figures 1-5
  solvent_source_audit.py         checks the solvent descriptors against the primary source
  build_property_ledger.py        builds the solvent property audit history (needs a licensed CRC table)
  split_property_ledger.py        derives the final property record from the audit history
  add_inchikeys.py                derives the InChIKeys (needs RDKit)

data/
  01_alloys/                      matrix, provenance tiers and per-pair provenance (44 elements)
  02_solvents/                    miscibility matrix, transcription audit, property values with
                                  per-value provenance, ThermoML measurements, withheld values,
                                  chemical classes (37 solvents)
  04_aqueous_multiphase/          matrix, node table and per-pair provenance (34 components)
  inchikey_map.csv                InChIKey, or the reason for its absence, for every component
  structural_*.csv                null model, hub coverage and bipartiteness tables (SI Tables S15-S17)
  fig2_witness_edges.csv          the 18 pairs drawn in Figure 2
  fig2_source_checks.csv          the reading of each Figure 2 pair in the original source
```

## Data sources and licences

| Relation | Source | Upstream terms |
|---|---|---|
| Binary alloys | Zhang et al., *Sci. Rep.* 7, 9577 (2017), doi:10.1038/s41598-017-09704-1 | CC BY 4.0 |
| Molecular solvents | Clavilier, Foy and Byrne, *Green Chem.* 27, 12151-12159 (2025), doi:10.1039/D5GC02901E | CC BY 3.0 Unported |
| Aqueous multiphase systems | Mace et al., *J. Am. Chem. Soc.* 134, 9094-9097 (2012), doi:10.1021/ja303183z | Copyrighted article; extracted factual labels only, with citation |

- **Binary alloys.** System-level miscibility as classified by the source, from assessed phase diagrams,
  calorimetry and accepted high-throughput first-principles evidence. Every pair carries a provenance
  tier, so any use can be restricted to one tier; the reported census uses the grounded tier.
- **Molecular solvents.** The source's matrix image was read cell by cell and cross-checked against an
  independent machine-readable digitization; 35 of 666 cells were corrected
  (`Table_S4_audit_summary.csv`). The Hansen parameters match the source's Table S2 exactly.
- **Aqueous multiphase systems.** The 106 phase-separating pairs reproduce the source's Table S2 pair
  list, and the cliques of the incompatibility graph reproduce the multiphase systems listed in the
  source's Supporting Information (Tables S3-S6). No article text or figures are included.
- **Figure 2.** Each of the 18 drawn pairs was read in the original source: Zhang et al., Supplementary
  Table S2; Mace et al., Figure 1; Clavilier, Foy and Byrne, Table 2 (`data/fig2_source_checks.csv`).
- **Not distributed.** The polymer-blend relation derives from a corpus published under CC BY-NC-ND 4.0
  (Liang et al., *Cell Rep. Phys. Sci.* 3, 100931 (2022)), and the ionic-liquid relation from NIST
  Standard Reference Database 147 (ILThermo); neither source's terms are confirmed to allow
  redistribution. The ionic-liquid relation can be rebuilt from ILThermo with
  `python3 code/ilthermo_claw_pipeline.py --extract --out il_out`; counts can differ if the database
  has changed since the extraction used in the article.

The files in `data/01_alloys`, `data/02_solvents`, `data/04_aqueous_multiphase` and
`data/inchikey_map.csv` are also archived as a dataset record:
https://doi.org/10.5281/zenodo.25173998.

## Solvent property values

`data/02_solvents/property_provenance.csv` gives the source, conditions and status of every
property value in `solvent_properties.csv`; `property_audit_history.csv` keeps every record examined,
including superseded and conflicting values.

- Sixteen permittivity and molar-volume values are primary measurements at 298.15 K located in the
  NIST/TRC ThermoML archive (`thermoml_retrieved.csv`, with method, purity, uncertainty and the original
  article). Where several pure-liquid records exist, the value used is their median, except for water
  permittivity (one record is a copper-oxide nanofluid), methanol permittivity (two records agree within
  0.001; the 99.99 mol% record is used) and DMC molar volume (the pycnometric record has an expanded
  uncertainty of 100 kg/m³). NIST checks ThermoML records for accuracy of representation but does not
  evaluate them critically. The two *p*-cymene density records agree with the authors' accepted
  manuscripts; the other records have not been compared with the printed articles.
- The permittivity of GVL (36.19) is evaluated at 298.15 K from the source's own correlation of its
  measurements over 263-313 K (Świergiel and Jadżyn, *Int. J. Thermophys.* 2012, 33, 783,
  https://doi.org/10.1007/s10765-012-1189-x, Equation 13); the arithmetic is in
  `property_provenance.csv`.
- Seven values with no source are withheld, not estimated (`missing_values.csv`). Each benchmark
  model uses the solvents with complete data for its descriptors.
- The permittivity of *p*-cymene (2.23) is taken from *Lange's Handbook of Chemistry*, 15th ed.
  (1999), Table 5.17, at 25 °C. It is a compiled value: the handbook gives no primary reference, and no
  primary measurement at 298.15 K was located.
- Seven molar masses, which no model uses, have no located source (status `UNRESOLVED`).
- 28 permittivities, 20 molar volumes and 29 molar masses trace to the CRC Handbook of Chemistry and
  Physics, but the edition that produced them is not identified (status `TRACED_EDITION_UNRESOLVED`).
- Three of those permittivities are single tabulated values with no temperature correlation in the
  source: DMC and 2-MeTHF at 298.2 K, and N-methyl-2-pyrrolidinone (32.55) at 293.2 K, the one
  permittivity in use not at 298.15 K. They are used as tabulated.

## Scope and limitations

- The test excludes every rule built on one value per component and one global threshold, however the
  value is obtained (tabulated, fitted or learned). It does not exclude multidimensional embeddings,
  pair-specific interaction parameters (a general Flory-Huggins χ<sub>ij</sub> is pair-specific),
  pair-specific thresholds, or predictors that do not reduce to a distance comparison.
- The polymer-blend corpus supports no impossibility claim: none of its 10 incompatibility triangles has
  a compatible hub.
- The ionic-liquid zero is a direct count for the recorded relation. A eutectic point is a solid-liquid
  equilibrium, not a miscibility gap; `python3 code/ilthermo_claw_pipeline.py --selfcheck` tests this
  convention.
- Every relation is a snapshot at stated conditions; miscibility depends on temperature, composition
  and molecular weight.

## Citation

Please cite the submitted manuscript (A. Ahmed, *A Graph-Theoretic Test Rules Out Fixed-Threshold
Single-Scalar Miscibility Descriptors*), the version of the software you used, and the primary source
of each relation you use.

- Ahmed, A. *claw-miscibility*, version 2.0.0. Zenodo (2026). https://doi.org/10.5281/zenodo.25176609.
- Ahmed, A. *Compiled compatibility relations for binary alloys, molecular solvents and aqueous
  multiphase systems, with per-pair provenance*, version 1.0. Zenodo (2026).
  https://doi.org/10.5281/zenodo.25173998.

## Licence

Code: MIT (`LICENSE`). Data in `data/`: CC BY 4.0, subject to the upstream terms in `LICENSE-DATA`.

## Funding

This work was supported by the Electric Vehicle Center at the University of Michigan and the State of
Michigan, and in part by the National Science Foundation through the University of Michigan Materials
Research Science and Engineering Center (MRSEC) under Award No. DMR-2309029.

## Contact

Alauddin Ahmed, alauddin@umich.edu.
