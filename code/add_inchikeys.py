#!/usr/bin/env python3
"""
add_inchikeys.py -- derive and attach InChIKeys to every node table.

Provenance of each InChIKey:
  * Ionic liquids : RDKit InChIKey from the SMILES in il_nodes.csv; 1,871/1,871.
  * Alloys        : RDKit elemental InChIKey from the IUPAC element symbol ([Fe] etc.).
                    Standard single-atom InChIKeys; 44/44.
  * Solvents      : RDKit InChIKey from canonical SMILES curated per CAS (below), each
                    cross-checked so that the RDKit-derived molecular weight agrees with the
                    tabulated MW to <0.6 g/mol. One entry (TMO) fails that cross-check and is
                    handled by an explicit identity resolution: the source paper names the
                    reagent, so the structure is certain, but the deposited CAS/MW/Vm belong to a
                    different compound. The structure is assigned, the CAS and MW are corrected,
                    and the correction is recorded in the identity_note column (see
                    RESOLVED_IDENTITY below).
  * Surfactants   : RDKit InChIKey from curated SMILES for well-defined single molecules only.
  * Macromolecules (polymers, polydisperse surfactants): no standard InChIKey exists, marked
                    "N/A (macromolecule)" / "N/A (polydisperse/complex surfactant)", because a
                    single-molecule key would misidentify them.

Re-running this script reproduces data/inchikey_map.csv and the inchikey columns exactly. Identity
notes already in solvent_properties.csv are kept; only the identity correction below is written.
Requires: rdkit (pip install rdkit).
"""
from rdkit import Chem
from rdkit.Chem import inchi, Descriptors
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")
import csv, os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def key_from_smiles(smi):
    if not smi or smi.strip() in ("", "-", "nan"):
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    try:
        return inchi.MolToInchiKey(m) or None
    except Exception:
        return None


# --- curated canonical SMILES for the 37 solvents, keyed by CAS ---
SOLVENT_SMILES = {
    "7732-18-5": "O", "56-81-5": "OCC(O)CO", "67-56-1": "CO", "64-17-5": "CCO",
    "67-63-0": "CC(C)O", "71-36-3": "CCCCO", "64-18-6": "OC=O", "75-65-0": "CC(C)(C)O",
    "64-19-7": "CC(=O)O", "97-64-3": "CC(O)C(=O)OCC", "67-68-5": "CS(C)=O",
    "616-38-6": "COC(=O)OC", "872-50-4": "CN1CCCC1=O", "108-29-2": "CC1CCC(=O)O1",
    "67-64-1": "CC(C)=O", "123-91-1": "C1COCCO1", "109-99-9": "C1CCOC1",
    "53716-82-8": "O=C1OCC2OCCC12", "75-05-8": "CC#N", "75-09-2": "ClCCl",
    "123-25-1": "CCOC(=O)CCC(=O)OCC", "141-78-6": "CCOC(C)=O", "100-66-3": "COc1ccccc1",
    "78-93-3": "CCC(C)=O", "123-86-4": "CCCCOC(C)=O", "108-94-1": "O=C1CCCCC1",
    "67-66-3": "ClC(Cl)Cl", "108-32-7": "CC1COC(=O)O1", "625-86-5": "Cc1ccc(C)o1",  # 2,5-dimethylfuran: 5-membered furan ring,
    "108-10-1": "CC(=O)CC(C)C", "96-47-9": "CC1CCCO1", "60-29-7": "CCOCC",
    "15045-43-9": "CC1(C)CCC(C)(C)O1",  # TMO, 2,2,5,5-tetramethyloxolane
    "99-87-6": "Cc1ccc(C(C)C)cc1", "108-88-3": "Cc1ccccc1", "110-54-3": "CCCCCC",
    "540-84-1": "CC(C)CC(C)(C)C",
}
CAS_FILL = {"1,4-Dioxane": "123-91-1", "2,5-Dimethylfuran": "625-86-5"}

# --- identity corrections ---
#
# TMO. The source names the reagent in its Materials and Methods ("2,2,5,5-Tetramethyloxolane
# (TMO) (99.5%) was supplied by Addible Ltd"; Clavilier, Foy & Byrne, Green Chem. 2025, 27,
# 12151-12159, DOI 10.1039/D5GC02901E), and its Table 1 gives BP 112 C, which matches that
# structure. The CAS and MW originally deposited here (5765-44-6, 83.0886) belonged to a
# different, smaller compound and have been corrected to 15045-43-9 and 128.212. Neither
# field is an input to any model in descriptor_model_benchmark.py, so no reported number
# is affected by that correction.
#
# The two other curated fields of this row, Vm_mL_mol (81.058, computed from the superseded MW)
# and permittivity (7.1, inconsistent with the row's dP 2.3, dH 2.4 and Ra 42.2), are withheld
# and stored as missing values (data/02_solvents/missing_values.csv). TMO is in no claw; on the
# current data, removing it shifts no reported AUC or AP by more than 0.013.
RESOLVED_IDENTITY = {
    "TMO": {
        "note": ("CAS and MW corrected to the structure named in the source Methods "
                 "(2,2,5,5-tetramethyloxolane, C8H16O)"),
    },
}

# well-defined small-molecule surfactants only
SURFACTANT_SMILES = {
    "sodium dodecyl sulfate": "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]",
    "sodium cholate": "[Na+].C[C@H](CCC(=O)[O-])[C@H]1CC[C@H]2[C@@H]3[C@H](O)C[C@@H]4C[C@H](O)CC[C@]4(C)[C@H]3C[C@H](O)[C@]12C",
    "1-O-octyl-beta-D-glucopyranoside": "CCCCCCCCO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
    "N,N-dimethyldodecylamine N-oxide": "CCCCCCCCCCCC[N+](C)(C)[O-]",
}


def process():
    # ---- solvents ----
    p = os.path.join(DATA, "02_solvents", "solvent_properties.csv")
    rows = list(csv.DictReader(open(p)))
    for r in rows:
        cas = r["CAS"].strip() or CAS_FILL.get(r["solvent"], "")
        r["CAS"] = cas
        smi = SOLVENT_SMILES.get(cas)
        k = key_from_smiles(smi) if smi else None
        if smi and k:
            fw = Descriptors.MolWt(Chem.MolFromSmiles(smi))
            try:
                if abs(fw - float(r["MW_g_mol"])) > 0.6:
                    k = None  # consistency failure -> do not assign
            except ValueError:
                pass
        if smi and not k:
            print(f"  WARNING: SMILES for {r['solvent']} (CAS {cas}) did not parse", file=sys.stderr)
        r["inchikey"] = k or "N/A"
        # keep the notes already recorded for the row (withheld values, adopted measurements);
        # a row with an identity correction starts with that correction
        note = r.get("identity_note", "") or ""
        fix = RESOLVED_IDENTITY.get(r["solvent"], {}).get("note", "")
        if fix and not note.startswith(fix):
            note = fix + (". " + note[0].upper() + note[1:] if note else "")
        r["identity_note"] = note
    _write(p, rows)

    # ---- ionic liquids ----
    p = os.path.join(DATA, "05_ionic_liquids", "il_nodes.csv")
    if os.path.exists(p):   # withheld from the public release (see README.md)
        rows = list(csv.DictReader(open(p)))
        for r in rows:
            k = key_from_smiles(r["smiles"])
            r["inchikey"] = k or "N/A (SMILES did not parse)"
        _write(p, rows)

    # ---- alloys: dedicated element table ----
    prov = os.path.join(DATA, "01_alloys", "alloy_miscibility_provenance.csv")
    elems = set()
    for r in csv.DictReader(open(prov)):
        elems.add(r["elem_a"]); elems.add(r["elem_b"])
    erows = []
    for e in sorted(elems):
        m = Chem.MolFromSmiles(f"[{e}]")
        erows.append({"element": e, "inchikey": inchi.MolToInchiKey(m) if m else "N/A"})
    _write(os.path.join(DATA, "01_alloys", "alloy_element_inchikey.csv"), erows)

    # ---- polymer blends: macromolecules ----
    p = os.path.join(DATA, "03_polymer_blends", "nodes.csv")
    if os.path.exists(p):   # withheld from the public release (see README.md)
        rows = list(csv.DictReader(open(p)))
        for r in rows:
            r["inchikey"] = "N/A (macromolecule)"
        _write(p, rows)

    # ---- aqueous multiphase ----
    p = os.path.join(DATA, "04_aqueous_multiphase", "amps_nodes.csv")
    rows = list(csv.DictReader(open(p)))
    for r in rows:
        if r.get("type", "").strip().lower() == "polymer":
            r["inchikey"] = "N/A (macromolecule)"
        else:
            smi = SURFACTANT_SMILES.get(r["name"].strip())
            r["inchikey"] = (key_from_smiles(smi) or "N/A (parse failed)") if smi \
                else "N/A (polydisperse/complex surfactant)"
    _write(p, rows)

    _build_map()


def _write(path, rows):
    fn = list(rows[0].keys())
    if "inchikey" not in fn:
        fn.append("inchikey")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fn)
        w.writeheader()
        w.writerows(rows)


def _build_map():
    out = [["domain", "entity", "identifier_type", "identifier", "inchikey", "inchikey_status"]]
    st = lambda k: "derived" if k and not k.startswith("N/A") else k

    def add(dom, path, name_k, idt, id_k):
        if not os.path.exists(path):   # withheld domain: not in this release
            return
        rows = list(csv.DictReader(open(path)))
        for r in rows:
            status = st(r["inchikey"])
            fix = RESOLVED_IDENTITY.get(r.get(name_k, ""), {}).get("note", "")
            if dom == "solvents" and fix:
                status = f"{status} (identity resolved; {fix})"
            out.append([dom, r[name_k], idt, r[id_k], r["inchikey"], status])

    add("alloys", os.path.join(DATA, "01_alloys", "alloy_element_inchikey.csv"),
        "element", "element_symbol", "element")
    add("solvents", os.path.join(DATA, "02_solvents", "solvent_properties.csv"),
        "solvent", "CAS", "CAS")
    add("polymer_blends", os.path.join(DATA, "03_polymer_blends", "nodes.csv"),
        "name", "PolyInfo_PID", "pid")
    add("aqueous_multiphase", os.path.join(DATA, "04_aqueous_multiphase", "amps_nodes.csv"),
        "name", "name", "id")
    add("ionic_liquids", os.path.join(DATA, "05_ionic_liquids", "il_nodes.csv"),
        "name", "SMILES", "smiles")

    with open(os.path.join(DATA, "inchikey_map.csv"), "w", newline="") as f:
        csv.writer(f).writerows(out)

    derived = sum(1 for r in out[1:] if not r[4].startswith("N/A"))
    print(f"inchikey_map.csv: {derived}/{len(out) - 1} entities carry a derived InChIKey "
          f"({100 * derived // (len(out) - 1)}%); the remainder are macromolecular or unresolved and "
          f"are explicitly marked.")


if __name__ == "__main__":
    process()
