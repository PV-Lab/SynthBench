#!/usr/bin/env python3
"""Build the extended ternary list consumed by run_mp_scale_extended.py.

Starts from the clean single-anion rules (build_clean_single_anion_list.py) and
keeps every compound they accept unchanged as group "clean". Compounds the clean
rules rejected only because of site assignment or anion count are re-examined:

  A  One anion from F Cl Br I O S Se Te N, but assign_sites() cannot place the
     cations (no alkali/alkaline-earth/rare-earth cation, e.g. ZnSnO3) or picks
     the wrong X (e.g. AcIO4). Model ABX.
  B  Two anions, both from that list (oxyhalides, chalcohalides, ...). Model MXX:
     one cation M and two anions X1, X2.
  C  One or two anions where at least one has no Shannon radius
     (P As Sb Bi C Si Ge H B). Model ABX or MXX; R2 cannot be evaluated.

Site rules
  * The anion is the element in formula position C (pymatgen electronegativity
    order, the last element of the reduced formula); the oxidation states must
    agree that it is negative.
  * ABX: A is the cation assign_sites() would pick (first A-site-list cation in
    formula order). If neither cation is on that list, A is the cation with the
    larger Shannon radius at CN 6 (nearest tabulated CN), ties to the lower
    charge; without radii for both, A is the less electronegative cation.
  * MXX: M is position A (the only cation), X1 is position C (the more
    electronegative anion), X2 is position B.

Checks applied to groups A-C, mirroring the clean list
  single integer charge per element; standard anion charges (halogen -1,
  O/S/Se/Te -2, N/P/As/Sb/Bi/B -3, C/Si/Ge -4, H -1); no zero-charge element;
  ICSD-observed cation charges; no lower-ranked guess that also passes with
  different charges; Pauling EN for all three elements; Shannon radii for all
  three ions when every anion has a tabulated radius (groups A, B).

Outputs
  data/extended_ternaries.csv                     accepted, all groups
  output_data/extended_audit/rejected.csv         everything else, with reason
  output_data/extended_audit/summary.md           counts by group, class, reason

Example:
    python analysis_scripts/build_extended_ternary_list.py
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent
for p in (str(PROJECT_ROOT), str(HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

import build_clean_single_anion_list as clean  # noqa: E402

HALIDES = {"F", "Cl", "Br", "I"}
CHALC = {"S", "Se", "Te"}
NO_RADIUS_CHARGE = {"P": -3, "As": -3, "Sb": -3, "Bi": -3, "B": -3,
                    "C": -4, "Si": -4, "Ge": -4, "H": -1}
ANION_CHARGE = {**clean.ANION_CHARGE, **NO_RADIUS_CHARGE}
SINGLE_CLASS = {**clean.ANION_CLASS,
                "P": "pnictide", "As": "pnictide", "Sb": "pnictide", "Bi": "pnictide",
                "C": "carbide", "Si": "silicide", "Ge": "silicide",
                "H": "hydride", "B": "boride"}
A_SITE_LIST = {"Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba",
               "Y", "Sc", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd",
               "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Ac", "Th"}
RECHECK = {"site_assignment_unsupported", "not_single_anion"}


def mixed_class(x1: str, x2: str) -> str:
    s = {x1, x2}
    if "O" in s and s & HALIDES:
        return "oxyhalide"
    if "O" in s and s & CHALC:
        return "oxychalcogenide"
    if s == {"O", "N"}:
        return "oxynitride"
    if s & CHALC and s & HALIDES:
        return "chalcohalide"
    if "N" in s and s & HALIDES:
        return "nitride halide"
    if len(s & HALIDES) == 2:
        return "mixed halide"
    if len(s & CHALC) == 2:
        return "mixed chalcogenide"
    return "other mixed-anion"


def _problem(charges, positions, Element):
    """Return a rejection reason for one integer guess, or None."""
    neg = [el for el, q in charges.items() if q < 0]
    if any(q == 0 for q in charges.values()):
        return "zero_charge_element"
    if len(neg) not in (1, 2) or any(el not in ANION_CHARGE for el in neg):
        return "unsupported_anion"
    if any(charges[el] != ANION_CHARGE[el] for el in neg):
        return "nonstandard_anion_charge"
    if positions[2] not in neg:
        return "anion_not_in_position_C"
    if len(neg) == 2 and positions[0] in neg:
        return "anion_not_in_position_C"
    for el, q in charges.items():
        if q > 0:
            allowed = Element(el).icsd_oxidation_states or Element(el).common_oxidation_states
            if q not in allowed:
                return "uncommon_cation_charge"
    return None


def _cation_order(cations, charges, shannon_radius, pauling_en):
    """Return (A, B) for two cations."""
    listed = [el for el in cations if el in A_SITE_LIST]
    if listed:
        a = listed[0]
        return a, next(el for el in cations if el != a)
    try:
        r = {el: shannon_radius(el, charges[el], 6) for el in cations}
        a = max(cations, key=lambda el: (r[el], -charges[el]))
    except KeyError:
        a = min(cations, key=lambda el: pauling_en(el))
    return a, next(el for el in cations if el != a)


def classify(formula: str) -> dict:
    base = clean.classify(formula)
    if base["status"] == "accepted":
        return {**base, "group": "clean", "model": "ABX",
                "site_1": base["A"], "site_2": base["B"], "site_3": base["X"],
                "n_1": base["n_A"], "n_2": base["n_B"], "n_3": base["n_X"],
                "ox_1": base["ox_A"], "ox_2": base["ox_B"], "ox_3": base["ox_X"]}
    if base["reason"] not in RECHECK:
        return base

    from pymatgen.core import Composition, Element
    from synthbench.filters.data_tables import pauling_en, shannon_radii_for_ion, shannon_radius
    from synthbench.reference_composition import normalize_ternary

    def reject(reason, detail=""):
        return {"formula_pretty": formula, "status": "rejected", "reason": reason,
                "detail": detail, "clean_reason": base["reason"]}

    norm = normalize_ternary(formula)
    positions = norm.elements
    counts = dict(zip(norm.elements, norm.amounts))
    comp = Composition(formula).reduced_composition
    guesses, per_site = comp._get_oxi_state_guesses(False, None, None, 0)
    charges = clean._single_integer_charges(per_site[0])
    if charges is None:
        return reject("mixed_or_fractional_charge", str(dict(guesses[0])))
    reason = _problem(charges, positions, Element)
    if reason:
        return reject(reason, str(charges))
    anions = sorted((el for el, q in charges.items() if q < 0), key=positions.index)
    for other in per_site[1:]:
        alt = clean._single_integer_charges(other)
        if alt is None or alt == charges or _problem(alt, positions, Element):
            continue
        if sorted((el for el, q in alt.items() if q < 0), key=positions.index) == anions:
            return reject("ambiguous_cation_charges", f"{charges} vs {alt}")

    if len(anions) == 1:
        x = anions[0]
        cations = [el for el in positions if el != x]
        try:
            a, b = _cation_order(cations, charges, shannon_radius, pauling_en)
        except KeyError as exc:
            return reject("missing_radius_or_en", f"no Pauling EN: {exc}")
        model, roles = "ABX", (a, b, x)
        chem_class = SINGLE_CLASS[x]
    else:
        model, roles = "MXX", (positions[0], positions[2], positions[1])
        chem_class = mixed_class(roles[1], roles[2])

    r2_possible = all(el in clean.ANION_CHARGE for el in anions)
    group = ("A" if model == "ABX" else "B") if r2_possible else "C"
    for el in roles:
        try:
            pauling_en(el)
        except KeyError:
            return reject("missing_radius_or_en", f"no Pauling EN for {el}")
        if r2_possible and not shannon_radii_for_ion(el, charges[el]):
            return reject("missing_radius_or_en", f"no Shannon radius for {el}{charges[el]:+d}")

    canonical = "".join(f"{el}{counts[el] if counts[el] != 1 else ''}" for el in roles)
    return {
        "formula_pretty": formula, "status": "accepted", "group": group, "model": model,
        "formula": canonical, "chem_class": chem_class, "r2_evaluable": int(r2_possible),
        "site_1": roles[0], "site_2": roles[1], "site_3": roles[2],
        "n_1": counts[roles[0]], "n_2": counts[roles[1]], "n_3": counts[roles[2]],
        "ox_1": charges[roles[0]], "ox_2": charges[roles[1]], "ox_3": charges[roles[2]],
    }


def _init(max_atoms):
    clean.MAX_ATOMS = max_atoms


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--parquet", type=Path,
                        default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "data" / "extended_ternaries.csv")
    parser.add_argument("--audit-dir", type=Path,
                        default=PROJECT_ROOT / "output_data" / "extended_audit")
    parser.add_argument("--max-atoms", type=int, default=clean.MAX_ATOMS)
    parser.add_argument("--max-rows", type=int, default=None)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args()

    import pandas as pd
    df = pd.read_parquet(args.parquet, columns=[
        "formula_pretty", "nelements", "icsd_positive_any", "energy_above_hull_min", "material_ids"])
    df = df[df["nelements"].astype(int) == 3].drop_duplicates("formula_pretty")
    if args.max_rows:
        df = df.head(args.max_rows)
    meta = {r.formula_pretty: r for r in df.itertuples(index=False)}

    t0 = time.time()
    results = []
    with Pool(args.workers, initializer=_init, initargs=(args.max_atoms,)) as pool:
        for i, rec in enumerate(pool.imap_unordered(classify, list(meta), chunksize=50), 1):
            results.append(rec)
            if i % 5000 == 0:
                print(f"  {i}/{len(meta)} checked ({time.time() - t0:.0f}s)", flush=True)
    for rec in results:
        m = meta[rec["formula_pretty"]]
        rec["icsd_positive"] = int(bool(m.icsd_positive_any))
        rec["energy_above_hull"] = m.energy_above_hull_min
        rec["material_ids"] = ";".join(m.material_ids) if m.material_ids is not None else ""
        rec.setdefault("r2_evaluable", 1)

    accepted = sorted((r for r in results if r["status"] == "accepted"),
                      key=lambda r: (r["group"], r["formula"]))
    rejected = sorted((r for r in results if r["status"] == "rejected"),
                      key=lambda r: r["formula_pretty"])
    fields = ["formula", "formula_pretty", "group", "model", "chem_class", "r2_evaluable",
              "site_1", "site_2", "site_3", "n_1", "n_2", "n_3", "ox_1", "ox_2", "ox_3",
              "icsd_positive", "energy_above_hull", "material_ids"]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(accepted)
    args.audit_dir.mkdir(parents=True, exist_ok=True)
    with (args.audit_dir / "rejected.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["formula_pretty", "reason", "clean_reason", "detail",
                                           "icsd_positive"], extrasaction="ignore")
        w.writeheader()
        w.writerows(rejected)

    def table(title, counter, pos_counter):
        return [f"| {title} | Formulas | ICSD-positive |", "|---|---:|---:|",
                *[f"| {k} | {v} | {pos_counter[k]} |" for k, v in counter.most_common()], ""]
    by_group = Counter(r["group"] for r in accepted)
    by_group_pos = Counter(r["group"] for r in accepted if r["icsd_positive"])
    by_class = Counter(f"{r['group']}: {r['chem_class']}" for r in accepted if r["group"] != "clean")
    by_class_pos = Counter(f"{r['group']}: {r['chem_class']}" for r in accepted
                           if r["group"] != "clean" and r["icsd_positive"])
    recheck = [r for r in rejected if r.get("clean_reason") in RECHECK]
    by_reason = Counter(r["reason"] for r in recheck)
    by_reason_pos = Counter(r["reason"] for r in recheck if r["icsd_positive"])
    lines = ["# Extended ternary list", "",
             f"{len(results)} unique ternary formulas; accepted {len(accepted)} "
             f"({sum(r['icsd_positive'] for r in accepted)} ICSD-positive).", "",
             *table("Group", by_group, by_group_pos),
             *table("Group: class (new compounds)", by_class, by_class_pos),
             "Rejections among compounds re-examined for groups A-C:", "",
             *table("Reason", by_reason, by_reason_pos)]
    (args.audit_dir / "summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"Wrote {args.out}\nWrote {args.audit_dir / 'rejected.csv'}\n"
          f"Wrote {args.audit_dir / 'summary.md'}\nElapsed {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
