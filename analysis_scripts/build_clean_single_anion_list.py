#!/usr/bin/env python3
"""Build the clean single-anion ternary list consumed by run_mp_scale.py --candidates.

A ternary is accepted only when its oxidation states identify exactly one anion
from F, Cl, Br, I, O, S, Se, Te, N and the current R1-R3 code can evaluate it
without falling back or mis-parsing. Every rejected formula is written to an
audit CSV with the first check it failed.

Checks, in order (rejection reason in brackets):
  0. Reduced formula has exactly three elements                [not_ternary]
  1. Reduced formula has at most --max-atoms atoms             [too_large_for_guess]
  2. pymatgen oxi_state_guesses returns a guess                [no_oxidation_guess]
  3. Every element has one integer charge (no averaged or
     split charges, e.g. Fe3O4, Al(NCl)3)                     [mixed_or_fractional_charge]
  4. Exactly one negative element and it is one of the nine;
     both other elements are strictly positive                 [not_single_anion]
  5. The anion has its standard charge (halogen -1,
     O/S/Se/Te -2, N -3)                                       [nonstandard_anion_charge]
  6. The anion is the most electronegative element             [anion_not_most_electronegative]
  7. Cation charges are ICSD-observed states for the element   [uncommon_cation_charge]
  8. No lower-ranked guess also passes 3-7 with different
     cation charges                                            [ambiguous_cation_charges]
  9. assign_sites() picks the same X and the runner class
     matches the anion class                                   [site_assignment_unsupported]
 10. Shannon radii (A/B/X) and Pauling EN exist                [missing_radius_or_en]

Accepted formulas are rewritten in A-B-X site order without brackets
(e.g. Ba(ClO4)2 is never accepted, Na2SO4 stays Na2SO4), so the filters'
regex parser and stoichiometry vectors are site-ordered and exact.

Example:
    python analysis_scripts/build_clean_single_anion_list.py
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

ANION_CLASS = {
    "O": "oxide",
    "F": "halide", "Cl": "halide", "Br": "halide", "I": "halide",
    "S": "chalcogenide", "Se": "chalcogenide", "Te": "chalcogenide",
    "N": "nitride",
}
ANION_CHARGE = {"O": -2, "S": -2, "Se": -2, "Te": -2, "N": -3,
                "F": -1, "Cl": -1, "Br": -1, "I": -1}
# CNs used for candidate radii when no structure is supplied (r2_ionic_radii default)
DEFAULT_CN = {"A": 12, "B": 6, "X": 6}

MAX_ATOMS = 40


def _single_integer_charges(per_site):
    """Return {element: int} if each element has one integer charge, else None."""
    charges = {}
    for element, states in per_site.items():
        values = set(states)
        if len(values) != 1:
            return None
        value = next(iter(values))
        if value != int(value):
            return None
        charges[element] = int(value)
    return charges


def _guess_problem(charges, pauling_en, Element):
    """Checks 4-7 on one integer guess. Return (reason, anion) with reason None if OK."""
    negative = [el for el, q in charges.items() if q < 0]
    if len(negative) != 1 or negative[0] not in ANION_CLASS:
        return "not_single_anion", None
    anion = negative[0]
    if any(q <= 0 for el, q in charges.items() if el != anion):
        return "not_single_anion", None
    if charges[anion] != ANION_CHARGE[anion]:
        return "nonstandard_anion_charge", anion
    try:
        if any(pauling_en(el) >= pauling_en(anion) for el in charges if el != anion):
            return "anion_not_most_electronegative", anion
    except KeyError:
        return "missing_radius_or_en", anion
    for el, q in charges.items():
        if el == anion:
            continue
        allowed = Element(el).icsd_oxidation_states or Element(el).common_oxidation_states
        if q not in allowed:
            return "uncommon_cation_charge", anion
    return None, anion


def classify(formula: str) -> dict:
    """Run every check on one formula; return an accepted or rejected record."""
    from pymatgen.core import Composition, Element
    from run_mp_scale import chem_class as runner_chem_class
    from synthbench.filters.base import assign_sites, stoichiometry_vector
    from synthbench.filters.data_tables import pauling_en, shannon_radii_for_ion

    def reject(reason, detail=""):
        return {"formula_pretty": formula, "status": "rejected", "reason": reason, "detail": detail}

    try:
        comp = Composition(formula).reduced_composition
    except Exception as exc:
        return reject("not_ternary", f"unparseable: {exc}")
    amounts = comp.get_el_amt_dict()
    if len(amounts) != 3:
        return reject("not_ternary", f"{len(amounts)} elements")
    if any(abs(n - round(n)) > 1e-8 for n in amounts.values()):
        return reject("not_ternary", "non-integer reduced amounts")
    if comp.num_atoms > MAX_ATOMS:
        return reject("too_large_for_guess", f"{int(comp.num_atoms)} atoms")

    try:
        guesses, per_site_list = comp._get_oxi_state_guesses(False, None, None, 0)
    except Exception as exc:
        return reject("no_oxidation_guess", f"pymatgen error: {exc}")
    if not guesses:
        return reject("no_oxidation_guess")

    charges = _single_integer_charges(per_site_list[0])
    if charges is None:
        return reject("mixed_or_fractional_charge", str(dict(guesses[0])))
    reason, anion = _guess_problem(charges, pauling_en, Element)
    if reason:
        return reject(reason, str(charges))

    for other in per_site_list[1:]:
        alt = _single_integer_charges(other)
        if alt is None or alt == charges:
            continue
        alt_reason, alt_anion = _guess_problem(alt, pauling_en, Element)
        if alt_reason is None and alt_anion == anion:
            return reject("ambiguous_cation_charges", f"{charges} vs {alt}")

    try:
        sites = assign_sites(formula)
    except ValueError as exc:
        return reject("site_assignment_unsupported", str(exc))
    if sites["X"][0] != anion:
        return reject("site_assignment_unsupported",
                      f"assign_sites X={sites['X'][0]} but anion is {anion}")
    counts = {el: int(round(n)) for el, n in amounts.items()}
    site_el = {s: sites[s][0] for s in ("A", "B", "X")}
    canonical = "".join(
        f"{site_el[s]}{counts[site_el[s]] if counts[site_el[s]] != 1 else ''}"
        for s in ("A", "B", "X")
    )
    try:
        check_sites = assign_sites(canonical)
        check_vector = stoichiometry_vector(canonical)
    except ValueError as exc:
        return reject("site_assignment_unsupported", f"canonical {canonical}: {exc}")
    if {s: check_sites[s][0] for s in ("A", "B", "X")} != site_el or \
            check_vector != [counts[site_el[s]] for s in ("A", "B", "X")]:
        return reject("site_assignment_unsupported", f"canonical {canonical} reassigns sites")
    cls = ANION_CLASS[anion]
    if runner_chem_class(canonical) != cls:
        return reject("site_assignment_unsupported",
                      f"runner class {runner_chem_class(canonical)} != {cls}")

    ox = {s: charges[site_el[s]] for s in ("A", "B", "X")}
    for s in ("A", "B", "X"):
        if not shannon_radii_for_ion(site_el[s], ox[s]):
            return reject("missing_radius_or_en", f"no Shannon radius for {site_el[s]}{ox[s]:+d}")
        try:
            pauling_en(site_el[s])
        except KeyError:
            return reject("missing_radius_or_en", f"no Pauling EN for {site_el[s]}")

    return {
        "formula_pretty": formula, "status": "accepted",
        "formula": canonical, "chem_class": cls,
        "A": site_el["A"], "B": site_el["B"], "X": site_el["X"],
        "n_A": counts[site_el["A"]], "n_B": counts[site_el["B"]], "n_X": counts[site_el["X"]],
        "ox_A": ox["A"], "ox_B": ox["B"], "ox_X": ox["X"],
    }


def main() -> None:
    global MAX_ATOMS
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--parquet", type=Path,
                        default=PROJECT_ROOT / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet")
    parser.add_argument("--out", type=Path,
                        default=PROJECT_ROOT / "data" / "clean_single_anion_ternaries.csv",
                        help="accepted list (a filter input, so it lives in data/)")
    parser.add_argument("--audit-dir", type=Path,
                        default=PROJECT_ROOT / "output_data" / "clean_single_anion_audit",
                        help="rejection CSV and summary")
    parser.add_argument("--max-atoms", type=int, default=MAX_ATOMS)
    parser.add_argument("--max-rows", type=int, default=None)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args()
    MAX_ATOMS = args.max_atoms

    import pandas as pd
    df = pd.read_parquet(args.parquet, columns=[
        "formula_pretty", "nelements", "icsd_positive_any",
        "energy_above_hull_min", "material_ids"])
    df = df[df["nelements"].astype(int) == 3].drop_duplicates("formula_pretty")
    if args.max_rows:
        df = df.head(args.max_rows)
    meta = {r.formula_pretty: r for r in df.itertuples(index=False)}

    t0 = time.time()
    results = []
    with Pool(args.workers, initializer=_set_max_atoms, initargs=(MAX_ATOMS,)) as pool:
        for i, rec in enumerate(pool.imap_unordered(classify, list(meta), chunksize=50), 1):
            results.append(rec)
            if i % 5000 == 0:
                print(f"  {i}/{len(meta)} checked ({time.time() - t0:.0f}s)", flush=True)

    for rec in results:
        m = meta[rec["formula_pretty"]]
        rec["icsd_positive"] = int(bool(m.icsd_positive_any))
        rec["energy_above_hull"] = m.energy_above_hull_min
        rec["material_ids"] = ";".join(m.material_ids) if m.material_ids is not None else ""

    accepted = sorted((r for r in results if r["status"] == "accepted"), key=lambda r: r["formula"])
    rejected = sorted((r for r in results if r["status"] == "rejected"), key=lambda r: r["formula_pretty"])

    args.out.parent.mkdir(parents=True, exist_ok=True)
    acc_fields = ["formula", "formula_pretty", "chem_class", "A", "B", "X", "n_A", "n_B", "n_X",
                  "ox_A", "ox_B", "ox_X", "icsd_positive", "energy_above_hull", "material_ids"]
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=acc_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(accepted)

    args.audit_dir.mkdir(parents=True, exist_ok=True)
    rej_path = args.audit_dir / "rejected.csv"
    with rej_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["formula_pretty", "reason", "detail", "icsd_positive"],
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rejected)

    by_reason = Counter(r["reason"] for r in rejected)
    by_reason_pos = Counter(r["reason"] for r in rejected if r["icsd_positive"])
    by_class = Counter(r["chem_class"] for r in accepted)
    by_class_pos = Counter(r["chem_class"] for r in accepted if r["icsd_positive"])
    lines = [
        "# Clean single-anion ternary list",
        "",
        f"Source: `{args.parquet.name}`; {len(results)} unique ternary formulas checked.",
        f"Accepted: **{len(accepted)}** ({sum(r['icsd_positive'] for r in accepted)} ICSD-positive).",
        "",
        "| Rejection reason | Formulas | ICSD-positive |",
        "|---|---:|---:|",
        *[f"| {k} | {v} | {by_reason_pos[k]} |" for k, v in by_reason.most_common()],
        "",
        "| Accepted class | Formulas | ICSD-positive |",
        "|---|---:|---:|",
        *[f"| {k} | {v} | {by_class_pos[k]} |" for k, v in by_class.most_common()],
        "",
    ]
    (args.audit_dir / "summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(f"Wrote {args.out}\nWrote {rej_path}\nWrote {args.audit_dir / 'summary.md'}")
    print(f"Elapsed {time.time() - t0:.0f}s")


def _set_max_atoms(value: int) -> None:
    global MAX_ATOMS
    MAX_ATOMS = value


if __name__ == "__main__":
    main()
