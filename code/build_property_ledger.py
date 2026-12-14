#!/usr/bin/env python3
"""
build_property_ledger.py -- one row per (solvent, property value), recording how that value
is justified.

Policy
------
1. Experimental measurement is preferred. Where it is used, both the original measurement
   and the compilation that carried it are named. Where the compilation does not carry the
   original reference, that fact is stated.
2. Where an authoritative fitted correlation is used instead (CRC, NIST, DIPPR), the
   equation, its coefficients, its stated validity range, the temperature it was evaluated
   at, and the arithmetic itself are all written out, in their own columns, so the number
   can be recomputed by hand.
3. Where a value cannot be confirmed, or two sources disagree, both values are recorded with
   full citations and a clarification note. Neither is preferred without a stated reason.
4. Everything left unresolved is emitted as a short verification queue.
   split_property_ledger.py then removes from the queue every row that a primary measurement
   in the NIST/TRC ThermoML archive has resolved.

solvent_properties.csv is not modified.

Sources
  S1  Clavilier, Foy & Byrne, Green Chem. 2025, 27, 12151-12159, SI Table S2.
      Hansen parameters and Ra. Verified 111/111 exact against the published table.
  S2  CRC Handbook of Chemistry and Physics, table "Permittivity (Dielectric Constants) of
      Liquids as a Function of Temperature". Gives a tabulated eps and, for most entries,
      coefficients of eps(T) = a + b*T + c*T^2 + d*T^3 with a stated validity range.
  S3  CRC Handbook of Chemistry and Physics, table "Physical Constants of Organic Compounds".
      Gives CAS number, molecular weight and density. Density is encoded as a four-decimal
      value with the measurement temperature appended as a superscript; in the spreadsheet
      export the two run together and a trailing zero is lost, so 0.86682 is 0.8668 at 20 C.
      This script decodes that and records the decoded temperature.

  Edition. The workbook does not state the edition it was extracted from, and CRC revises these
  tables between editions, so S2/S3 citations record the Handbook without an edition and the
  status column marks those rows TRACED_EDITION_UNRESOLVED.

Usage
  python3 build_property_ledger.py
  python3 build_property_ledger.py --queue
"""
import argparse
import csv
import math
import os
import re
import sys

try:
    import openpyxl
except ImportError:
    sys.exit("openpyxl required: pip install openpyxl")

HERE = os.path.dirname(os.path.abspath(__file__))
PROPS = os.path.join(HERE, "..", "data", "02_solvents", "solvent_properties.csv")
OUT = os.path.join(HERE, "..", "data", "02_solvents", "property_audit_history.csv")
QUEUE = os.path.join(HERE, "..", "data", "02_solvents", "verification_queue.csv")

# The CRC Handbook workbook is licensed material and is not distributed. Point CRC_XLSX at a
# licensed local copy to rebuild the audit history; the deposited outputs do not need it.
CRC_XLSX = os.environ.get("CRC_XLSX", "")

CITE_S1 = ("Clavilier, Foy & Byrne, Green Chem. 2025, 27, 12151-12159, "
           "DOI 10.1039/D5GC02901E, SI Table S2")
CITE_S2 = ("CRC Handbook of Chemistry and Physics, "
           "'Permittivity (Dielectric Constants) of Liquids as a Function of Temperature'")
CITE_S3 = ("CRC Handbook of Chemistry and Physics, "
           "'Physical Constants of Organic Compounds'")
NO_PRIMARY = ("original measurement not carried in the extracted table; "
              "see the printed table's reference list")

T_EVAL = 298.15

# Temperatures (K) of the CRC values used as tabulated, where the table gives no correlation. The
# workbook's temperature column is not read; these are the temperatures printed beside the values in
# the table "Permittivity (Dielectric Constant) of Liquids" (95th edition, W. M. Haynes, Ed., 2014, as
# transcribed in the chemicals library 1.5.2). A new tabulated entry must be added here by hand.
TABULATED_T = {"DMC": "298.2", "NMP": "293.2", "2-MeTHF": "298.2"}
TABULATED_NOTE = {"NMP": ("; the table gives this value at 293.2 K and no temperature correlation, so it is "
                          "used as tabulated: the one permittivity in use not at 298.15 K")}

# Permittivities taken from the source's own correlation of its measurements, where the CRC
# table has no entry and the NIST/TRC ThermoML archive has no record at 298.15 K. The equation is
# evaluated at T_EVAL inside the measured range and the arithmetic is written out.
SWIERGIEL_2012 = ("J. \u015awiergiel and J. Jad\u017cyn, Int. J. Thermophys. 2012, 33, 783-794, "
                  "DOI 10.1007/s10765-012-1189-x (open access, CC BY 2.0)")
# Permittivities taken from a named handbook table at 25 C where no primary measurement at
# 298.15 K was located. The handbook value is a compilation, which the clarification states.
HANDBOOK_EPS = {
    "p-Cymene": dict(source=("Lange's Handbook of Chemistry, 15th ed. (J. A. Dean, ed.), "
                             "McGraw-Hill, New York 1999, ISBN 0-07-016384-7, Table 5.17, p. 5.110"),
                     locator="Table 5.17, p. 5.110: '2.243 (20), 2.23 (25)'",
                     tabulated="2.23", superseded="2.2307",
                     note=("compiled value; the handbook names no primary reference for it (its "
                           "Section 5.6.4 refers to Maryott and Smith, NBS Circular 514, 1951, "
                           "which lists 2.243 at 20 C with no temperature coefficient); no "
                           "primary measurement at 298.15 K was located")),
}
PRIMARY_EPS = {
    "GVL": dict(source=SWIERGIEL_2012, locator="Equation 13 (Figure 8a)", A="4.095", B="9570",
                rng="263 - 313", superseded="36.0",
                note=("static permittivity measured by the source from 500 Hz to 5 MHz on GVL "
                      "of at least 99% purity (Sigma-Aldrich); the source's empirical equation "
                      "fitted to its measurements, evaluated inside the measured range")),
}

# study name -> name as it appears in the CRC tables
CRC_NAME = {
    "Water": "Water", "Glycerol": "Glycerol", "Methanol": "Methanol", "Ethanol": "Ethanol",
    "Isopropanol": "2-Propanol", "n-Butanol": "1-Butanol", "Formic acid": "Formic acid",
    "t-Butanol": "2-Methyl-2-propanol", "Acetic acid": "Acetic acid",
    "Ethyl lactate": "Ethyl lactate", "DMSO": "Dimethyl sulfoxide",
    "DMC": "Dimethyl carbonate", "NMP": "N-Methyl-2-pyrrolidinone", "GVL": None,
    "Acetone": "Acetone", "1,4-Dioxane": "1,4-Dioxane", "THF": "Tetrahydrofuran",
    "Cyrene": None, "Acetonitrile": "Acetonitrile", "DCM": "Dichloromethane",
    "Diethyl succinate": "Diethyl succinate", "Ethyl acetate": "Ethyl acetate",
    "Anisole": "Anisole", "MEK": "2-Butanone", "n-Butyl acetate": "Butyl acetate",
    "Cyclohexanone": "Cyclohexanone", "Chloroform": "Trichloromethane",
    "Propylene carbonate": "Propylene carbonate", "2,5-Dimethylfuran": None,
    "MIBK": "4-Methyl-2-pentanone", "2-MeTHF": "2-Methyltetrahydrofuran",
    "Diethyl ether": "Diethyl ether", "TMO": None, "p-Cymene": None,
    "Toluene": "Toluene", "Hexane": "Hexane", "Isooctane": "2,2,4-Trimethylpentane",
}


PHYS_ALIAS = {
    "NMP": ["1-Methyl-2-pyrrolidinone", "N-Methyl-2-pyrrolidinone"],
    "DMC": ["Dimethyl carbonate", "Carbonic acid dimethyl ester"],
    "Ethyl lactate": ["Ethyl lactate", "Ethyl 2-hydroxypropanoate"],
    "GVL": ["gamma-Valerolactone", "5-Methyl-2(3H)-furanone",
            "Dihydro-5-methyl-2(3H)-furanone"],
    "2,5-Dimethylfuran": ["2,5-Dimethylfuran"],
    "p-Cymene": ["p-Cymene", "1-Methyl-4-(1-methylethyl)benzene"],
    "Cyrene": ["Dihydrolevoglucosenone"],
    "TMO": ["2,2,5,5-Tetramethyltetrahydrofuran", "2,2,5,5-Tetramethyloxolane"],
    "Water": ["Water"],
}
INORGANIC = {"Water"}


def resolve(table, study_name, mapped):
    """Try the mapped CRC name, then declared synonyms, then a case-insensitive match."""
    for cand in ([mapped] if mapped else []) + PHYS_ALIAS.get(study_name, []):
        if cand and cand in table:
            return table[cand]
    low = {k.lower(): v for k, v in table.items()}
    for cand in ([mapped] if mapped else []) + PHYS_ALIAS.get(study_name, []):
        if cand and cand.lower() in low:
            return low[cand.lower()]
    return None


def load_crc():
    if not CRC_XLSX or not os.path.exists(CRC_XLSX):
        sys.exit("Set CRC_XLSX to a licensed local copy of the CRC Handbook workbook "
                 "(not distributed with this package).")
    wb = openpyxl.load_workbook(CRC_XLSX, data_only=True)
    eps, phys = {}, {}
    ws = wb["Permittivity (Dielectric Consta"]
    for r in ws.iter_rows(min_row=4):
        n = r[1].value
        if isinstance(n, str):
            eps.setdefault(n.strip(), dict(
                eps=r[3].value, a=r[4].value, b=r[6].value, c=r[8].value,
                d=r[9].value, rng=r[10].value, row=r[1].row))
    ws = wb["PHYSICAL CONSTANTS OF ORGANIC C"]
    for r in ws.iter_rows(min_row=3):
        n = r[2].value
        if isinstance(n, str):
            phys.setdefault(n.strip(), dict(
                cas=r[6].value, mw=r[7].value, rho=r[11].value, row=r[2].row))
    return eps, phys


def decode_rho(raw):
    """CRC density cells concatenate a 4-decimal density with a superscript temperature,
    losing a trailing zero. 0.86682 -> (0.8668, 20 C). Returns (rho, T_C, ambiguous)."""
    if raw is None:
        return None, None, False
    s = f"{float(raw):.10f}".rstrip("0")
    m = re.match(r"^(\d+\.\d{4})(\d*)$", s)
    if not m:
        return None, None, True
    rho = float(m.group(1))
    tail = m.group(2)
    if tail == "":
        return rho, None, True
    t = int(tail) if len(tail) >= 2 else int(tail) * 10
    return rho, t, len(tail) == 1


def poly(rec, T):
    if rec["a"] is None:
        return None
    v = float(rec["a"])
    for k, p in (("b", 1), ("c", 2), ("d", 3)):
        if rec[k] is not None:
            v += float(rec[k]) * T ** p
    return v


def longhand(rec, T):
    parts = [f"{float(rec['a']):.6g}"]
    for k, p in (("b", 1), ("c", 2), ("d", 3)):
        if rec[k] is not None:
            parts.append(f"({float(rec[k]):.6g})*{T}^{p}")
    return "eps(T) = " + " + ".join(parts) + f" = {poly(rec, T):.6f}"


def rng_ok(rec, T):
    if not isinstance(rec["rng"], str):
        return None, None
    m = re.findall(r"\d+", rec["rng"])
    if len(m) < 2:
        return None, None
    lo, hi = int(m[0]), int(m[1])
    return f"{lo} - {hi}", (lo <= T <= hi)


COLS = ["solvent", "field", "value_in_use", "basis", "primary_experimental_source",
        "compiling_source", "compiling_locator", "equation", "coefficients",
        "numerical_evaluation", "T_evaluated_K", "T_range_K", "within_stated_range",
        "alternative_value", "alternative_source", "clarification", "verify_priority"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queue", action="store_true")
    args = ap.parse_args()

    eps_tab, phys_tab = load_crc()
    rows = list(csv.DictReader(open(PROPS)))
    out = []

    def add(**kw):
        out.append([kw.get(c, "") for c in COLS])

    for r in rows:
        s = r["solvent"]
        cn = CRC_NAME.get(s)
        er = resolve(eps_tab, s, cn)
        pr = resolve(phys_tab, s, cn)

        # ---------------- Hansen triple and Ra: fully verified against the source ------
        for f, col in (("dD", "dD_S2_MPa05"), ("dP", "dP_S2_MPa05"), ("dH", "dH_S2_MPa05")):
            add(solvent=s, field=f, value_in_use=r[col], basis="experimental_compiled",
                primary_experimental_source=NO_PRIMARY, compiling_source=CITE_S1,
                compiling_locator="Table S2",
                clarification="verified exact against the published table",
                verify_priority="")
        add(solvent=s, field="Ra_from_water", value_in_use=r["Ra_from_water_S2"],
            basis="fitted_equation", compiling_source=CITE_S1, compiling_locator="Equation 1",
            equation="Ra^2 = 4(dD-dD_w)^2 + (dP-dP_w)^2 + (dH-dH_w)^2",
            numerical_evaluation="recomputed from the Hansen triple; reproduces 37/37",
            clarification=("deposited column is a recomputation, not a transcription; six rows "
                           "of the printed Table S2 disagree with its own Equation 1 by 0.1"),
            verify_priority="")

        # ---------------- molecular weight -------------------------------------------
        if pr and pr["mw"] is not None:
            same = abs(float(pr["mw"]) - float(r["MW_g_mol"])) < 0.01
            add(solvent=s, field="MW_g_mol", value_in_use=r["MW_g_mol"],
                basis="experimental_compiled" if same else "conflict",
                primary_experimental_source="derivable from structure; not a measurement",
                compiling_source=CITE_S3, compiling_locator=f"row {pr['row']}",
                alternative_value=pr["mw"] if not same else "",
                alternative_source=CITE_S3 if not same else "",
                clarification="matches CRC exactly" if same else "disagrees with CRC",
                verify_priority="" if same else "A")
        else:
            add(solvent=s, field="MW_g_mol", value_in_use=r["MW_g_mol"],
                basis="experimental_compiled" if s in INORGANIC else "unresolved",
                primary_experimental_source="derivable from structure; not a measurement",
                clarification=("inorganic; not in the organic-compounds table, derived from "
                               "structure instead" if s in INORGANIC
                               else "not located in CRC under any mapped name or synonym"),
                verify_priority="" if s in INORGANIC else "B")

        # ---------------- permittivity -------------------------------------------------
        if not r["permittivity"].strip():
            add(solvent=s, field="permittivity", value_in_use="", basis="withheld",
                clarification=("no source of any tier located and no ThermoML record by "
                               "InChIKey; withheld rather than estimated"),
                verify_priority="A")
            dep = None
        else:
            dep = float(r["permittivity"])
        if dep is None:
            pass
        elif s in HANDBOOK_EPS:
            q = HANDBOOK_EPS[s]
            add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                basis="handbook_table", primary_experimental_source="not given by the handbook",
                compiling_source=q["source"], compiling_locator=q["locator"],
                equation="", coefficients="",
                numerical_evaluation=f"tabulated as {q['tabulated']} at 25 C; used as {r['permittivity']}",
                T_evaluated_K=T_EVAL, T_range_K="", within_stated_range=True,
                alternative_value=f"{q['superseded']} (value before replacement; no source located)",
                alternative_source="", clarification=q["note"], verify_priority="")
        elif s in PRIMARY_EPS:
            q = PRIMARY_EPS[s]
            v = float(q["A"]) + float(q["B"]) / T_EVAL
            add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                basis="fitted_equation", primary_experimental_source=q["source"],
                compiling_source=q["source"], compiling_locator=q["locator"],
                equation="eps(T) = A + B/T",
                coefficients=f"A={q['A']}, B={q['B']} K",
                numerical_evaluation=(f"eps(T) = {q['A']} + {q['B']}/{T_EVAL} = {v:.4f}; "
                                      f"used as {r['permittivity']}"),
                T_evaluated_K=T_EVAL, T_range_K=q["rng"], within_stated_range=True,
                alternative_value=f"{q['superseded']} (value before replacement; no source located)",
                alternative_source="",
                clarification=q["note"], verify_priority="")
        elif er is None:
            add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                basis="unresolved", compiling_source="none located",
                clarification=("absent from the CRC permittivity table under any name or "
                               "substructure searched; source of the deposited value unknown"),
                verify_priority="A")
        else:
            pv = poly(er, T_EVAL)
            rs, ok = rng_ok(er, T_EVAL)
            tab_eps = er["eps"]
            if pv is not None and abs(dep - pv) < 5e-4:
                add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                    basis="fitted_equation", primary_experimental_source=NO_PRIMARY,
                    compiling_source=CITE_S2, compiling_locator=f"row {er['row']}",
                    equation="eps(T) = a + b*T + c*T^2 + d*T^3",
                    coefficients=f"a={er['a']}, b={er['b']}, c={er['c']}, d={er['d']}",
                    numerical_evaluation=longhand(er, T_EVAL), T_evaluated_K=T_EVAL,
                    T_range_K=rs, within_stated_range=ok,
                    alternative_value=tab_eps,
                    alternative_source=f"{CITE_S2}, tabulated eps column",
                    clarification=("reproduces the deposited value exactly"
                                   + ("" if ok else "; EVALUATED OUTSIDE THE STATED RANGE")),
                    verify_priority="" if ok else "B")
            elif tab_eps is not None and abs(dep - float(tab_eps)) < 5e-3:
                add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                    basis="experimental_compiled", primary_experimental_source=NO_PRIMARY,
                    compiling_source=CITE_S2, compiling_locator=f"row {er['row']}",
                    alternative_value="", T_evaluated_K=f"{TABULATED_T[s]} (tabulated)",
                    clarification=("matches the CRC tabulated eps column to rounding"
                                   + TABULATED_NOTE.get(s, "")),
                    verify_priority="")
            else:
                alts = []
                if pv is not None:
                    alts.append(f"{pv:.4f} (equation at {T_EVAL} K)")
                if tab_eps is not None:
                    alts.append(f"{tab_eps} (tabulated column)")
                add(solvent=s, field="permittivity", value_in_use=r["permittivity"],
                    basis="conflict", compiling_source=CITE_S2,
                    compiling_locator=f"row {er['row']}",
                    equation="eps(T) = a + b*T + c*T^2 + d*T^3",
                    coefficients=f"a={er['a']}, b={er['b']}, c={er['c']}, d={er['d']}",
                    numerical_evaluation=longhand(er, T_EVAL) if pv else "",
                    T_evaluated_K=T_EVAL, T_range_K=rs, within_stated_range=ok,
                    alternative_value="; ".join(alts), alternative_source=CITE_S2,
                    clarification=("deposited value disagrees with CRC; both retained, "
                                   "neither adopted, pending an original measurement"),
                    verify_priority="A")

        # ---------------- molar volume --------------------------------------------------
        if not r["Vm_mL_mol"].strip():
            add(solvent=s, field="Vm_mL_mol", value_in_use="", basis="withheld",
                clarification=("no source of any tier located and no ThermoML record by "
                               "InChIKey; withheld rather than estimated"),
                verify_priority="A")
            continue
        depv = float(r["Vm_mL_mol"])
        if pr and pr["rho"] is not None:
            rho, tC, amb = decode_rho(pr["rho"])
            if rho:
                mw = float(r["MW_g_mol"])
                v = mw / rho
                TK = (tC + 273.15) if tC else None
                if TK and abs(TK - T_EVAL) < 0.51:
                    alpha = None
                    plausible = abs(depv - v) < 0.05
                    note = ("CRC density is already at the evaluation temperature; deposited "
                            + ("reproduces MW/rho" if plausible else "does not reproduce MW/rho"))
                elif TK:
                    alpha = ((depv - v) / v) / (T_EVAL - TK)
                    plausible = 2e-4 < alpha < 2e-3
                    note = (f"deposited implies expansivity {alpha:.2e} /K between {TK} K and "
                            f"{T_EVAL} K; " + ("consistent with a liquid" if plausible
                            else "physically implausible for a liquid"))
                else:
                    alpha = None
                    plausible = False
                    note = "CRC density carries no decodable temperature superscript"
                add(solvent=s, field="Vm_mL_mol", value_in_use=r["Vm_mL_mol"],
                    basis="experimental_compiled" if plausible else "conflict",
                    primary_experimental_source=NO_PRIMARY, compiling_source=CITE_S3,
                    compiling_locator=f"row {pr['row']}, density cell {pr['rho']}",
                    equation="Vm = MW / rho",
                    coefficients=f"MW={mw}, rho={rho} at {tC} C"
                                 + (" [superscript ambiguous]" if amb else ""),
                    numerical_evaluation=f"{mw} / {rho} = {v:.3f} mL/mol at {TK} K",
                    T_evaluated_K=TK, T_range_K="", within_stated_range="",
                    alternative_value=f"{v:.3f} (from CRC density at {tC} C)",
                    alternative_source=CITE_S3,
                    clarification=note,
                    verify_priority="" if plausible else "A")
            else:
                add(solvent=s, field="Vm_mL_mol", value_in_use=r["Vm_mL_mol"],
                    basis="unresolved", clarification="CRC density cell could not be decoded",
                    verify_priority="B")
        else:
            add(solvent=s, field="Vm_mL_mol", value_in_use=r["Vm_mL_mol"], basis="unresolved",
                compiling_source="none located",
                clarification="absent from the CRC physical-constants table; source unknown",
                verify_priority="A")

    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLS)
        w.writerows(out)

    q = [o for o in out if o[COLS.index("verify_priority")]]
    q.sort(key=lambda o: (o[COLS.index("verify_priority")], o[1], o[0]))
    with open(QUEUE, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["priority", "solvent", "field", "deposited", "what_is_wrong",
                    "what_would_settle_it"])
        for o in q:
            fld = o[1]
            settle = {
                "permittivity": "a measured relative permittivity at 293-298 K with an "
                                "original citation, or the compilation the deposited value came from",
                "Vm_mL_mol": "a measured liquid density at a stated temperature with an "
                             "original citation",
                "MW_g_mol": "confirm the structure and the CRC row",
            }.get(fld, "an original measurement with citation")
            w.writerow([o[COLS.index("verify_priority")], o[0], fld, o[2],
                        o[COLS.index("clarification")], settle])

    if args.queue:
        print(open(QUEUE).read())
        return 0

    from collections import Counter
    print(f"ledger rows: {len(out)}  ({len(rows)} solvents)")
    print("basis:", dict(Counter(o[3] for o in out)))
    print(f"\nneeding verification: {len(q)}")
    print("  priority A:", sum(1 for o in q if o[COLS.index('verify_priority')] == "A"))
    print("  priority B:", sum(1 for o in q if o[COLS.index('verify_priority')] == "B"))
    print(f"\nwrote {os.path.relpath(OUT, HERE)}")
    print(f"wrote {os.path.relpath(QUEUE, HERE)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
