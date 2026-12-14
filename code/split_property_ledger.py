#!/usr/bin/env python3
"""
split_property_ledger.py -- separate the final provenance record from the audit history.

This script writes the final record from the audit history and the retrieved ThermoML records.

  property_provenance.csv   only the values in use, each with an explicit status:
        PRIMARY_MEASUREMENT_ADOPTED       the value in use is a primary measurement at 298.15 K
                                          from the NIST/TRC ThermoML archive (one record, or
                                          the median of the records); the values it replaced
                                          are carried in conflicting_value
        VERIFIED                          traced to a named source, conditions recorded
        TRACED_EDITION_UNRESOLVED         reproduces the CRC eps(T) correlation at 298.15 K,
                                          but the edition that produced it is still to be confirmed
        MATCHES_SOURCE_CORRELATION        reproduces the source's own correlation; the source's
                                          tabulated value differs, and both are recorded
        CONFLICT_BOTH_RECORDED            deposited value and an independent value disagree;
                                          both are carried, neither is adopted
        UNRESOLVED                        no source located
        NOT_FOUND_TO_STANDARD             withheld; no estimate is substituted

The audit history (property_audit_history.csv) keeps every row, including superseded and
conflicting values and the compiled derivations, and is not modified here.

Where a NIST/TRC ThermoML measurement at exactly 298.15 K exists for a field, the record closest
to the value in use is carried in independent_check with method, purity and DOI. The status is
PRIMARY_MEASUREMENT_ADOPTED exactly when the value in use equals one of those records, or the
median of all of them (the mean of the central two for an even count), as exact decimals; no
tolerance is applied, so a value that merely lies near a measurement is not relabelled.
"""
import collections
import csv
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "..", "data", "02_solvents")
HIST = os.path.join(D, "property_audit_history.csv")
FINAL = os.path.join(D, "property_provenance.csv")
TMOML = os.path.join(D, "thermoml_retrieved.csv")
QUEUE = os.path.join(D, "verification_queue.csv")

COLS = ["solvent", "field", "value_used", "status", "source", "conditions",
        "equation_and_arithmetic", "independent_check", "conflicting_value", "note"]

ADOPTED_NOTE = ("Resolved: the value in use is {what} at 298.15 K in the NIST/TRC ThermoML "
                "archive ({where}). The values it replaced are in conflicting_value; "
                "property_audit_history.csv keeps the full audit trail.")


def exact(s):
    """A decimal string as an exact rational, or None."""
    try:
        return Fraction((s or "").strip())
    except (ValueError, ZeroDivisionError):
        return None


def median(xs):
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def main():
    rows = list(csv.DictReader(open(HIST)))
    tm = {}
    if os.path.exists(TMOML):
        for r in csv.DictReader(open(TMOML)):
            tm.setdefault(r["solvent"] + "|" + r["dataset_field"], []).append(r)
    out = []
    for r in rows:
        raw = r["compiling_source"] or ""
        src = raw.replace("[EDITION TBD], ", "").replace("[EDITION TBD]", "")
        edition_open = raw.startswith("CRC Handbook")
        if r["basis"] == "withheld":
            status = "NOT_FOUND_TO_STANDARD"
        elif r["basis"] == "conflict":
            status = "CONFLICT_BOTH_RECORDED"
        elif r["basis"] == "unresolved":
            status = "UNRESOLVED"
        elif edition_open:
            status = "TRACED_EDITION_UNRESOLVED"
        else:
            status = "VERIFIED"
        k = r["solvent"] + "|" + r["field"]
        used = exact(r["value_in_use"])
        recs = []
        for t in tm.get(k, []):
            s = (t["derived_Vm_mL_mol"] or t["measured_value"]).strip()
            v = exact(s)
            if v is not None:
                recs.append((v, s, t))
        chk = ""
        if recs:
            # Where several independent records exist, report the one closest to the value in
            # use so the comparison is against the most relevant measurement rather than an
            # arbitrary last row (one water record, for instance, is a nanofluid, not pure
            # water, and must not become the reference). Ties go to the earlier record.
            v, vs, t = min(recs, key=lambda m: abs(m[0] - used)) if used is not None else recs[0]
            chk = (f"{vs} ({t['method'] or 'method not stated'}, {t['purity_mol_pct']} mol%, "
                   f"298.15 K, {t['doi']})")
            if len(recs) > 1:
                chk += f"; {len(recs)} independent records"
        # A value in use that is a primary measurement at 298.15 K is resolved, whatever the
        # compiled basis recorded for the value it replaced. The test is exact equality with one
        # record or with the median of the records.
        adopted = ""
        if status != "NOT_FOUND_TO_STANDARD" and used is not None and recs:
            if any(used == m[0] for m in recs):
                adopted = "record"
            elif used == median([m[0] for m in recs]):
                adopted = "median"
        alt = r["alternative_value"] or ""
        source = src or "no source located"
        conditions = (f"T={r['T_evaluated_K']} K"
                      + (f"; correlation valid {r['T_range_K']}" if r["T_range_K"] else ""))
        equation = r["numerical_evaluation"]
        conflicting = alt
        note = r["clarification"]
        if adopted:
            status = "PRIMARY_MEASUREMENT_ADOPTED"
            n = len(recs)
            if adopted == "record":
                source = ("NIST/TRC ThermoML archive, primary measurement "
                          "(record in independent_check)")
                t = next(m[2] for m in recs if m[0] == used)
                equation = (f"from measured density {t['measured_value'].strip()} {t['units']}"
                            if t["derived_Vm_mL_mol"].strip() else "measured directly")
                note = ADOPTED_NOTE.format(what="a primary measurement",
                                           where="record in independent_check")
            else:
                source = (f"NIST/TRC ThermoML archive, median of {n} primary measurements "
                          "(records in thermoml_retrieved.csv)")
                equation = "median of " + ", ".join(
                    m[1] for m in sorted(recs, key=lambda m: m[0]))
                note = ADOPTED_NOTE.format(what=f"the median of the {n} primary measurements",
                                           where="closest record in independent_check")
            conditions = "T=298.15 K"
            # The values the measurement replaced: the compiled alternative, if any, with its
            # source, and the value carried before the replacement (deposited_value in the
            # ThermoML retrieval), if it differs from both.
            parts = []
            if alt:
                parts.append(f"{alt}, compiled in {src}" if src and src != "none located" else alt)
            dep = (recs[0][2]["deposited_value"] or "").strip()
            if exact(dep) is not None and exact(dep) != used and alt.split(" ")[0] != dep:
                parts.append(f"{dep} (value before replacement)")
            conflicting = "; ".join(parts)
            assert conflicting, f"{k}: adopted row with nothing superseded"
        # Where the only disagreement is between two representations of the same compilation
        # (its tabulated column versus its own correlation) and they agree closely, that is an
        # internal inconsistency of the source, not a conflict about the value.
        if status.startswith("CONFLICT") and "equation at" in alt:
            try:
                eq = float(alt.split(" ")[0])
                u = float(r["value_in_use"])
                if u and abs(u - eq) / eq < 5e-3:
                    status = "MATCHES_SOURCE_CORRELATION; source's own tabulated value differs"
            except (ValueError, ZeroDivisionError):
                pass
        if status.startswith("CONFLICT") and edition_open:
            status = "CONFLICT_BOTH_RECORDED; EDITION_UNRESOLVED"
        # The note is inherited from the audit history and describes the situation before
        # resolution. Leaving it in place would make a resolved row read as unsettled.
        if status.startswith("MATCHES_SOURCE_CORRELATION"):
            note = ("The value in use reproduces the source's own temperature correlation at "
                    "298.15 K. The source's separately tabulated value differs; both are "
                    "recorded. No independent primary measurement was located, so this row is "
                    "disclosed rather than resolved.")
        out.append(dict(
            solvent=r["solvent"], field=r["field"], value_used=r["value_in_use"], status=status,
            source=source, conditions=conditions, equation_and_arithmetic=equation,
            independent_check=chk, conflicting_value=conflicting, note=note))
    with open(FINAL, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        w.writerows(out)
    c = collections.Counter(x["status"] for x in out)
    print(f"wrote {os.path.relpath(FINAL, HERE)}  ({len(out)} rows)")
    for k, v in sorted(c.items()):
        print(f"  {k}: {v}")
    assert not any("[EDITION TBD]" in str(x) for x in out), "placeholder leaked into FINAL"

    # The queue lists open items only: a row resolved by a primary measurement leaves it.
    resolved = {(x["solvent"], x["field"]) for x in out
                if x["status"] == "PRIMARY_MEASUREMENT_ADOPTED"}
    if os.path.exists(QUEUE):
        with open(QUEUE, newline="") as f:
            rd = csv.DictReader(f)
            qcols, q = rd.fieldnames, list(rd)
        keep = [x for x in q if (x["solvent"], x["field"]) not in resolved]
        with open(QUEUE, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=qcols)
            w.writeheader()
            w.writerows(keep)
        print(f"wrote {os.path.relpath(QUEUE, HERE)}  ({len(keep)} open items; "
              f"{len(q) - len(keep)} resolved by measurement removed)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
