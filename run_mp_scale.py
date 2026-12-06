#!/usr/bin/env python3
"""run_mp_scale.py - Step 4: Materials Project database evaluation (PRODUCTION).

Rewrite of the v0.3 scaffold (a pre-data placeholder that printed
"Once Aaron's CSV is available..."). It implements the database-scale evaluation
described in the manuscript and writes the per-row evaluation table that the
headline MP numbers are computed from.

METHODOLOGY:
    * Candidate population and ICSD ground-truth labels come from the full
        cleaned MP ternary parquet.
    * R1 uses the class-specific ICSD-positive stoichiometry reference by default;
        --r1-reference litmp selects the legacy 102-compound reference.
    * R2/R3 reference formulas, oxidation states, and polymorph-specific CNs come
        from the ICSD-positive polymorph JSON database. Each polymorph is evaluated
        independently and a compound passes when any polymorph passes.
  * 7 chemistry classes: oxide, halide, chalcogenide, nitride, carbide,
    hydride, intermetallic_or_other - by anion priority
    (halide > O > S/Se/Te > N > C > H). Validated 100% vs the setB labels.
  * Oxidation states: most-probable guess from pymatgen
        Composition.oxi_state_guesses(). Compounds with no guess are evaluated on
        R1 only.
    * Leave-one-out excludes the candidate's own formula from every reference:
        its R1 stoichiometry entry and all of its R2/R3 reference polymorphs.

VALIDATION:
  --validate first reproduces the 41-compound experimental retrospective via
  run_experimental.py against the database-scale ICSD reference
  (R1nR2nR3 F1 = 0.727 LOO at HR=10%). If it fails, the MP run aborts.

INPUT: full candidate parquet plus the ICSD-positive polymorph JSON reference
    directory and class-specific R1 CSV.
OUTPUT: a fresh folder under output_data/ containing mp_eval_per_row.csv,
     ox_cache.json, and Figure4_redraw.pdf/.png unless figures are skipped.

Usage:
  pip install pymatgen pandas pyarrow
    python run_mp_scale.py --validate
    python run_mp_scale.py --max-rows 3000                    # quick smoke test
"""
from __future__ import annotations
import argparse, csv, json, os, signal, subprocess, sys, tempfile, time
from datetime import datetime
from pathlib import Path
from collections import defaultdict

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from synthbench import r1_stoichiometry, r2_ionic_radii, r3_electronegativity
from synthbench.datasets import LITmp_AlkPnX
from synthbench.filters.r2_ionic_radii import ReferenceCompound
from synthbench.filters.base import parse_formula, stoichiometry_vector, assign_sites

HALIDES = {"F", "Cl", "Br", "I"}
CHALC = {"S", "Se", "Te"}


def chem_class(formula: str) -> str:
    els = {el for el, _ in parse_formula(formula)}
    if els & HALIDES: return "halide"
    if "O" in els:    return "oxide"
    if els & CHALC:   return "chalcogenide"
    if "N" in els:    return "nitride"
    if "C" in els:    return "carbide"
    if "H" in els:    return "hydride"
    return "intermetallic_or_other"


_OX_CACHE: dict = {}
_PymatgenComposition = None
_OX_TIMEOUT_S = 4.0        # per-compound cap on pymatgen oxi_state_guesses (SIGALRM)
_OX_MAX_ATOMS = 40         # skip oxi_state_guesses for reduced formulas larger than this
_OX_TIMEOUTS = 0           # counter: compounds that hit the timeout
_OX_SKIPPED_BIG = 0        # counter: compounds skipped for being too large
_OX_METHOD = "guess"       # "guess" = oxi_state_guesses (composition); "bv" = bond valence (structure)
_BV = None                 # cached BVAnalyzer instance (bond-valence mode)


class _OxTimeout(Exception):
    pass


def _ox_alarm(signum, frame):
    raise _OxTimeout()


# Install the SIGALRM handler at import (main thread for the CLI script). If that
# fails (e.g. imported off the main thread), the timeout is simply disabled and
# oxi_state_guesses runs unbounded, exactly as before.
_OX_TIMEOUT_ENABLED = False
try:
    signal.signal(signal.SIGALRM, _ox_alarm)
    _OX_TIMEOUT_ENABLED = True
except (ValueError, AttributeError):
    pass


def load_ox_cache(path: str):
    """Load previously computed oxidation states (formula -> {A,B,X} or None)."""
    global _OX_CACHE
    if path and os.path.exists(path):
        try:
            with open(path) as f:
                raw = json.load(f)
            _OX_CACHE = {k: (None if v is None else {kk: int(vv) for kk, vv in v.items()})
                         for k, v in raw.items()}
            print(f"  [cache] reusing {len(_OX_CACHE)} cached oxidation states from {path}",
                  flush=True)
        except Exception:
            _OX_CACHE = {}


def save_ox_cache(path: str):
    if path:
        try:
            with open(path, "w") as f:
                json.dump(_OX_CACHE, f)
        except Exception:
            pass


def oxidation_states(formula: str):
    """Return {'A':int,'B':int,'X':int} (most-probable guess) or None.

    Wrapped in a SIGALRM timeout so no single pathological composition can hang the
    run, and pre-filtered by atom count (oxi_state_guesses is combinatorial and
    stalls on large reduced formulas). A None result means the compound is scored on
    R1 only - identical to pymatgen returning no guess.
    """
    global _PymatgenComposition, _OX_TIMEOUTS, _OX_SKIPPED_BIG
    if formula in _OX_CACHE:
        return _OX_CACHE[formula]
    res = None
    try:
        if _PymatgenComposition is None:
            from pymatgen.core import Composition as _PymatgenComposition  # noqa
        comp_obj = _PymatgenComposition(formula)
        if comp_obj.num_atoms > _OX_MAX_ATOMS:
            _OX_SKIPPED_BIG += 1
            _OX_CACHE[formula] = None
            return None
        if _OX_TIMEOUT_ENABLED:
            signal.setitimer(signal.ITIMER_REAL, _OX_TIMEOUT_S)
        try:
            guesses = comp_obj.oxi_state_guesses()
            if guesses:
                g = guesses[0]
                sites = assign_sites(formula)
                res = {s: int(round(g[sites[s][0]])) for s in ("A", "B", "X")}
        finally:
            if _OX_TIMEOUT_ENABLED:
                signal.setitimer(signal.ITIMER_REAL, 0)  # always disarm
    except _OxTimeout:
        _OX_TIMEOUTS += 1
        res = None
    except Exception:
        res = None
    _OX_CACHE[formula] = res
    return res


def _to_structure(cell):
    """Best-effort convert a parquet structure cell to a pymatgen Structure."""
    from pymatgen.core import Structure
    if isinstance(cell, Structure):
        return cell
    if isinstance(cell, dict):
        try:
            return Structure.from_dict(cell)
        except Exception:
            pass
    if isinstance(cell, (str, bytes)):
        s = cell.decode() if isinstance(cell, bytes) else cell
        for fmt in ("json", "cif"):
            try:
                return Structure.from_str(s, fmt=fmt)
            except Exception:
                pass
    if cell.__class__.__name__ == "Atoms" or hasattr(cell, "get_positions"):
        try:
            from pymatgen.io.ase import AseAtomsAdaptor
            return AseAtomsAdaptor.get_structure(cell)
        except Exception:
            pass
    return None


def bv_oxidation_states(struct_cell, formula):
    """Site oxidation states {'A','B','X'} from bond valence on the structure, or None.

    The structure-based counterpart to oxidation_states(): BVAnalyzer assigns a signed
    valence to every atom from bond lengths (deterministic, far higher coverage than the
    combinatorial composition guesser, which is the gap that makes the guess path under-
    cover). Each site's integer charge is the modal BV valence over that element's atoms.
    Cached under a 'bv::' key so a guess-cache and a bv-cache can share one file. Wrapped
    in the same SIGALRM timeout; the atom-count pre-filter is intentionally NOT applied
    (BVAnalyzer is not combinatorial and handles large cells).
    """
    from collections import Counter
    global _OX_TIMEOUTS, _BV
    key = "bv::" + formula
    if key in _OX_CACHE:
        return _OX_CACHE[key]
    res = None
    try:
        st = _to_structure(struct_cell)
        if st is not None:
            sites = assign_sites(formula)
            if _BV is None:
                from pymatgen.analysis.bond_valence import BVAnalyzer
                _BV = BVAnalyzer()
            if _OX_TIMEOUT_ENABLED:
                signal.setitimer(signal.ITIMER_REAL, _OX_TIMEOUT_S)
            try:
                valences = _BV.get_valences(st)   # one signed valence per atom, structure order
            finally:
                if _OX_TIMEOUT_ENABLED:
                    signal.setitimer(signal.ITIMER_REAL, 0)
            by_el = defaultdict(list)
            for site, v in zip(st.sites, valences):
                try:
                    sym = site.specie.symbol
                except Exception:
                    sym = site.species_string
                by_el[sym].append(int(round(v)))
            ox, ok = {}, True
            for s in ("A", "B", "X"):
                vs = by_el.get(sites[s][0])
                if not vs:
                    ok = False
                    break
                ox[s] = Counter(vs).most_common(1)[0][0]
            res = ox if ok else None
    except _OxTimeout:
        _OX_TIMEOUTS += 1
        res = None
    except Exception:
        res = None
    _OX_CACHE[key] = res
    return res


def load_ternaries(parquet_path: str, max_rows=None, cache_path=None):
    import pandas as pd
    df = pd.read_parquet(parquet_path)
    df = df[df["nelements"].astype(int) == 3]
    if max_rows:
        df = df.head(max_rows)
    # Prefer the clean reduced-formula string ('formula_pretty'); the 'composition'
    # column in MP exports is often a Composition/dict that will not parse as text.
    formula_col = "formula_pretty" if "formula_pretty" in df.columns else "composition"
    struct_col = None
    if _OX_METHOD == "bv":
        for c in ("Atoms", "structure", "Structure", "atoms"):
            if c in df.columns:
                struct_col = c
                break
        if struct_col is None:
            raise SystemExit("ERROR: --ox-method bv needs a structure column "
                             "(looked for Atoms/structure/Structure); none in the parquet.")
        print(f"  [load] oxidation: bond valence from structure column '{struct_col}'", flush=True)
    else:
        print("  [load] oxidation: oxi_state_guesses (composition)", flush=True)
    out = []
    n_skipped = 0
    n_total = len(df)
    t0 = time.time()
    for i, (_, r) in enumerate(df.iterrows(), 1):
        comp = str(r[formula_col])
        try:
            stoich = stoichiometry_vector(comp)
        except Exception:
            n_skipped += 1
        else:
            if len(stoich) != 3:
                n_skipped += 1
            else:
                ox = bv_oxidation_states(r[struct_col], comp) if _OX_METHOD == "bv" else oxidation_states(comp)
                out.append({
                    "composition": comp,
                    "stoich": stoich,
                    "icsd": bool(r["icsd_positive_any"]),
                    "ehull": float(r["energy_above_hull_min"]),
                    "chem_class": chem_class(comp),
                    "ox": ox,
                    "R1": None, "R2": None, "R3": None, "R123": None,
                })
        if i % 2000 == 0:
            n_ox = sum(1 for t in out if t["ox"] is not None)
            print(f"  [load] {i}/{n_total} rows | {len(out)} ternaries | "
                  f"{n_ox} oxidation states | {_OX_TIMEOUTS} timed out, "
                  f"{_OX_SKIPPED_BIG} too-large | {int(time.time()-t0)}s elapsed", flush=True)
            save_ox_cache(cache_path)
    save_ox_cache(cache_path)
    print(f"  [load] parsed {len(out)} ternaries from column '{formula_col}'; "
          f"skipped {n_skipped} of {n_total} ternary rows "
          f"(a high skip count means the formula column did not parse).", flush=True)
    return out


def load_json_ternaries(json_dir, max_rows=None):
    """Load one composition from each analyzed formula-level JSON record.

    The formula-level record supplies composition, oxidation states, chemistry
    class, and ICSD label. Each nested polymorph becomes an independent variant
    with its own effective coordination numbers.
    """
    def polymorph_coordination(polymorph):
        effective = (polymorph.get("coordination", {})
                     .get("effective", {})
                     .get("coordination", {}))
        result = {}
        for source_site, target_site in (("A", "A"), ("B", "B"), ("C", "X")):
            cn = effective.get(source_site, {}).get("cn")
            if cn is not None:
                try:
                    result[target_site] = int(cn)
                except (TypeError, ValueError):
                    pass
        return result or None

    def variants_from_record(record):
        variants = []
        for polymorph in record.get("polymorphs", []):
            variants.append({
                "material_id": polymorph.get("material_id"),
                "coordination_numbers": polymorph_coordination(polymorph),
            })
        return variants or [{"material_id": None, "coordination_numbers": None}]

    out = []
    skipped = 0
    files = sorted(Path(json_dir).glob("*.json"))
    for path in files:
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            comp = record.get("reduced_formula") or record.get("formula")
            if not comp:
                raise ValueError("missing formula")
            stoich = stoichiometry_vector(comp)
            if len(stoich) != 3:
                raise ValueError("not ternary")
            ox_values = (record.get("ox_A"), record.get("ox_B"), record.get("ox_C"))
            ox = None if any(value is None for value in ox_values) else {
                "A": int(ox_values[0]), "B": int(ox_values[1]), "X": int(ox_values[2])
            }
            out.append({
                "composition": comp,
                "stoich": stoich,
                "icsd": bool(record.get("icsd_positive", False)),
                "ehull": None,
                "chem_class": record.get("chem_class") or chem_class(comp),
                "ox": ox,
                "variants": variants_from_record(record),
                "R1": None, "R2": None, "R3": None, "R123": None,
            })
        except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError):
            skipped += 1
        if max_rows is not None and len(out) >= max_rows:
            break
    n_variants = sum(len(record.get("variants", [])) for record in out)
    print(f"  [load] parsed {len(out)} formula records and {n_variants} polymorph variants "
          f"from JSON directory '{json_dir}'; skipped {skipped}.", flush=True)
    return out


def load_clean_candidates(path, max_rows=None):
    """Load the clean single-anion list written by build_clean_single_anion_list.py.

    Formulas are already in A-B-X site order without brackets, and the
    oxidation states and chemistry class were validated there, so nothing is
    re-guessed here.
    """
    out = []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            out.append({
                "composition": row["formula"],
                "formula_pretty": row["formula_pretty"],
                "stoich": [int(row["n_A"]), int(row["n_B"]), int(row["n_X"])],
                "sites": {"A": row["A"], "B": row["B"], "X": row["X"]},
                "icsd": row["icsd_positive"] == "1",
                "ehull": float(row["energy_above_hull"]) if row["energy_above_hull"] else None,
                "chem_class": row["chem_class"],
                "ox": {"A": int(row["ox_A"]), "B": int(row["ox_B"]), "X": int(row["ox_X"])},
                "R1": None, "R2": None, "R3": None, "R123": None,
            })
            if max_rows is not None and len(out) >= max_rows:
                break
    print(f"  [load] {len(out)} clean single-anion candidates from {path}", flush=True)
    return out


def load_clean_references(json_dir, clean_rows):
    """ICSD-positive clean formulas that have a polymorph JSON record.

    Class, oxidation states and site order come from the clean list. Polymorph
    CNs are mapped to A/B/X by element, because the JSON A/B/C labels follow
    formula order rather than site roles.
    """
    from pymatgen.core import Composition
    def key(amounts):
        return frozenset((el, int(round(n))) for el, n in amounts.items())

    clean = {key({t["sites"][s]: n for s, n in zip(("A", "B", "X"), t["stoich"])}): t
             for t in clean_rows if t["icsd"]}
    # JSON files are named by reduced formula; skip the rest without reading them
    wanted = {t["formula_pretty"] for t in clean_rows if t["icsd"]}
    out, matched = [], set()
    for path in sorted(Path(json_dir).glob("*.json")):
        if path.stem not in wanted:
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            comp = record.get("reduced_formula") or record.get("formula")
            t = clean.get(key(Composition(comp).reduced_composition.get_el_amt_dict()))
        except (OSError, json.JSONDecodeError, ValueError, TypeError, AttributeError):
            continue
        if t is None or t["composition"] in matched:
            continue
        role = {el: site for site, el in t["sites"].items()}
        variants = []
        for polymorph in record.get("polymorphs", []):
            effective = (polymorph.get("coordination", {}).get("effective", {})
                         .get("coordination", {}))
            cns = {}
            for entry in effective.values():
                site = role.get((entry or {}).get("element"))
                if site and entry.get("cn") is not None:
                    try:
                        cns[site] = int(entry["cn"])
                    except (TypeError, ValueError):
                        pass
            variants.append({"material_id": polymorph.get("material_id"),
                             "coordination_numbers": cns or None})
        matched.add(t["composition"])
        out.append({**t, "variants": variants or [{"material_id": None,
                                                    "coordination_numbers": None}]})
    n_pos = len(clean)
    print(f"  [load] {len(out)} of {n_pos} clean ICSD-positive formulas have polymorph JSONs "
          f"in '{json_dir}' and are used as R2/R3 references", flush=True)
    return out


def clean_class_stoich_reference(clean_rows):
    """R1 reference from clean ICSD-positive formulas: {class: {sorted_stoich: formulas}}."""
    refs = defaultdict(lambda: defaultdict(set))
    for t in clean_rows:
        if t["icsd"]:
            refs[t["chem_class"]][tuple(sorted(t["stoich"]))].add(t["composition"])
    return refs


def build_class_references(ternaries):
    pools = defaultdict(list)
    for t in ternaries:
        if t["icsd"] and t["ox"] is not None:
            for variant in t.get("variants", [{"coordination_numbers": None}]):
                pools[t["chem_class"]].append(ReferenceCompound(
                    formula=t["composition"], stoichiometry=t["stoich"],
                    oxidation_states=t["ox"],
                    coordination_numbers=variant.get("coordination_numbers")))
    return pools


def load_class_stoich_reference(path: str):
    """Load class-specific sorted stoichiometry keys for R1.

    Returns {class: {sorted_stoich: set of formulas}} so R1 can leave the
    candidate's own formula out.
    """
    refs = defaultdict(lambda: defaultdict(set))
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            counts = [
                row.get("stoich_n1", row.get("stoich_A")),
                row.get("stoich_n2", row.get("stoich_B")),
                row.get("stoich_n3", row.get("stoich_C")),
            ]
            if any(value is None for value in counts):
                raise ValueError(
                    "Class stoichiometry reference must contain either "
                    "stoich_n1/stoich_n2/stoich_n3 or stoich_A/stoich_B/stoich_C"
                )
            key = tuple(sorted(int(value) for value in counts))
            formulas = row.get("representative_formulas") or ""
            refs[row["chem_class"]][key].update(f for f in formulas.split(";") if f)
    return refs


def evaluate(ternaries, pools, hr, loo=False, r1_reference="litmp",
             class_stoich_reference=None):
    from pymatgen.core import Composition
    litmp = [(r.stoichiometry, Composition(r.formula).reduced_composition) for r in LITmp_AlkPnX]
    t0 = time.time()
    for i, t in enumerate(ternaries):
        if i % 5000 == 0 and i:
            print(f"    ...{i}/{len(ternaries)} ({time.time()-t0:.0f}s)", flush=True)
        comp, ox = t["composition"], t["ox"]
        # Leave-one-out applies to every reference-based filter: the candidate's
        # own formula never counts as its R1, R2 or R3 match.
        own = {comp, t.get("formula_pretty", comp)}
        try:
            if r1_reference == "class-stoich":
                key = tuple(sorted(t["stoich"]))
                holders = class_stoich_reference.get(t["chem_class"], {}).get(key, set())
                t["R1"] = bool(holders - own) if loo else bool(holders)
            else:
                stoichs = litmp
                if loo:
                    own_comp = Composition(t.get("formula_pretty", comp)).reduced_composition
                    stoichs = [(s, c) for s, c in litmp if c != own_comp]
                t["R1"] = bool(r1_stoichiometry(comp, hr, [s for s, _ in stoichs]).passed)
        except Exception:
            t["R1"] = None
        variants = t.get("variants", [{"coordination_numbers": None}])
        if ox is None:
            t["R2"] = t["R3"] = None
        else:
            ref = pools.get(t["chem_class"], [])
            if loo:
                ref = [r for r in ref if r.formula not in own]
            variant_r2, variant_r3 = [], []
            for variant in variants:
                coordination_numbers = variant.get("coordination_numbers")
                try:
                    variant_r2.append(bool(r2_ionic_radii(
                        comp, hr, ref, ox, coordination_numbers).passed))
                except Exception:
                    variant_r2.append(None)
                try:
                    variant_r3.append(bool(r3_electronegativity(
                        comp, hr, ref, ox).passed))
                except Exception:
                    variant_r3.append(None)
            t["R2"] = True if True in variant_r2 else (None if all(v is None for v in variant_r2) else False)
            t["R3"] = True if True in variant_r3 else (None if all(v is None for v in variant_r3) else False)
            t["polymorph_pass_counts"] = {
                "total": len(variants),
                "R2": sum(v is True for v in variant_r2),
                "R3": sum(v is True for v in variant_r3),
            }
        if None in (t["R1"], t["R2"], t["R3"]):
            t["R123"] = None
        else:
            t["R123"] = t["R1"] and t["R2"] and t["R3"]


def ef(rows, base_rate):
    ev = [t for t in rows if t["R123"] is not None]
    ret = sum(1 for t in ev if t["R123"])
    tp = sum(1 for t in ev if t["R123"] and t["icsd"])
    prec = tp / ret if ret else 0.0
    return ret, tp, prec, (prec / base_rate if base_rate else 0.0), len(ev)


def run_validation() -> bool:
    print("=== VALIDATION: reproducing the 41-compound experimental retrospective ===")
    try:
        out = subprocess.run(
            [sys.executable, str(HERE / "run_experimental.py"),
             "--reference", "icsd-db", "--skip-analysis",
             "--out-dir", str(Path(tempfile.gettempdir()) / "_mpval")],
            capture_output=True, text=True, encoding="utf-8", timeout=300)
        txt = out.stdout + out.stderr
        # Check the R1R2R3 line itself, not any "0.727" elsewhere in the output.
        line = next((l for l in txt.splitlines() if l.strip().startswith("R1R2R3 ")), "")
        ok = "F1=0.727" in line
        print("  experimental retrospective reproduced (R1nR2nR3 LOO F1=0.727):", ok)
        if not ok:
            print(txt[-800:])
        return ok
    except Exception as e:
        print("  validation could not run:", e)
        return False


def make_result_dir(requested: str | None) -> Path:
    """Create a fresh MP-scale result directory under ``output_data``."""
    base = Path(requested) if requested else HERE / "output_data" / "mp_scale_results"
    if not base.is_absolute():
        base = HERE / base
    if not base.exists():
        base.mkdir(parents=True, exist_ok=True)
        return base
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    candidate = base.with_name(f"{base.name}_{stamp}")
    suffix = 2
    while candidate.exists():
        candidate = base.with_name(f"{base.name}_{stamp}_{suffix}")
        suffix += 1
    candidate.mkdir(parents=True, exist_ok=False)
    return candidate


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parquet", required=False,
                    default=str(HERE / "data" / "mp_with_icsd_labels_20260110_cleaned.parquet"),
                    help="Full MP ternary candidate population")
    ap.add_argument("--json-dir", default=str(HERE / "data" / "icsd_polymorph_reference_json_v2"),
                    help="ICSD-positive polymorph JSON directory used for R2/R3 references")
    ap.add_argument("--hr", type=float, default=10.0)
    ap.add_argument("--loo", action="store_true", default=True,
                    help="leave-self-out: exclude each candidate from its own R1, R2 and R3 references")
    ap.add_argument("--validate", action="store_true",
                    help="reproduce the experimental retrospective first; abort if it fails")
    ap.add_argument("--max-rows", type=int, default=None)
    ap.add_argument("--out", default="mp_eval_per_row.csv",
                    help="CSV filename written inside --out-dir")
    ap.add_argument("--out-dir", default=None,
                    help="result directory under output_data; existing directories get a timestamped sibling")
    ap.add_argument("--skip-figures", action="store_true",
                    help="skip automatic Figure 4 redraw generation")
    ap.add_argument("--ox-cache", default=None,
                    help="JSON cache of oxidation states, reused across runs (resumable). "
                         "Defaults to ox_cache.json inside the result directory. "
                         "Delete it to recompute from scratch or after changing the method.")
    ap.add_argument("--ox-timeout", type=float, default=4.0,
                    help="per-compound seconds cap on pymatgen oxi_state_guesses")
    ap.add_argument("--max-atoms", type=int, default=40,
                    help="skip oxidation states for reduced formulas larger than this "
                         "(oxi_state_guesses is combinatorial and stalls on large cells)")
    ap.add_argument("--match", choices=["any", "mean"], default="any",
                    help="R2/R3 site-matching rule: 'any' = within HR%% of the closest reference "
                         "(default; the reported rule); 'mean' = within HR%% of the reference mean "
                         "(alternative, for comparison)")
    ap.add_argument("--ox-method", choices=["guess", "bv"], default="guess",
                    help="oxidation states from the composition guesser (guess, ~24%% coverage on "
                         "MP ternaries) or bond valence (bv), which requires a structure column in "
                         "the parquet; this MP export carries only atomic numbers, so bv is inert here.")
    ap.add_argument("--regime", choices=["strict", "loose"], default="strict",
                    help="R2/R3 reference restriction: 'strict' = same X-anion and same B-charge "
                         "(the headline regime); 'loose' = relax both (higher-coverage throughput regime)")
    ap.add_argument("--r1-reference", choices=["litmp", "class-stoich"],
                    default="class-stoich",
                    help="R1 reference: class-specific ICSD-positive stoichiometries "
                        "(default) or the 102-compound LITmp pool")
    ap.add_argument("--class-stoich-reference",
                    default=str(HERE / "data" / "class_stoich_reference_formula_order.csv"),
                    help="CSV generated by build_class_stoich_reference.py")
    ap.add_argument("--candidates", default=None,
                    help="clean single-anion list from build_clean_single_anion_list.py; when set, "
                         "it replaces the parquet as the candidate population, supplies oxidation "
                         "states and classes, restricts R2/R3 references to its ICSD-positive "
                         "formulas, and (with class-stoich) builds R1 from them")
    args = ap.parse_args()
    result_dir = make_result_dir(args.out_dir)
    args.out = result_dir / Path(args.out).name
    args.ox_cache = args.ox_cache or str(result_dir / "ox_cache.json")
    print(f"Results directory: {result_dir}")

    global _OX_TIMEOUT_S, _OX_MAX_ATOMS, _OX_METHOD
    _OX_TIMEOUT_S = args.ox_timeout
    _OX_MAX_ATOMS = args.max_atoms
    _OX_METHOD = args.ox_method
    from synthbench.filters import base as _fbase
    _fbase.MATCH_MODE = args.match
    _fbase.LOOSE_MATCH = (args.regime == "loose")
    print(f"\nR2/R3 site-matching rule: {args.match.upper()}  |  regime: {args.regime.upper()}")
    class_stoich = None
    if args.candidates:
        print(f"Candidates: clean single-anion list {args.candidates}")
    elif args.r1_reference == "class-stoich":
        class_stoich = load_class_stoich_reference(args.class_stoich_reference)
        print(f"R1 reference: class-specific stoichiometries from {args.class_stoich_reference}")
    else:
        print("R1 reference: LITmp_AlkPnX (102 compounds)")

    if args.validate and not run_validation():
        sys.exit("ABORT: experimental validation failed - MP numbers would not be trustworthy.")

    if args.candidates:
        tern = load_clean_candidates(args.candidates, args.max_rows)
        clean_all = tern if args.max_rows is None else load_clean_candidates(args.candidates)
        if args.r1_reference == "class-stoich":
            class_stoich = clean_class_stoich_reference(clean_all)
            print("R1 reference: class-specific stoichiometries of clean ICSD-positive formulas")
    else:
        load_ox_cache(args.ox_cache)
        input_path = args.parquet
        print(f"\nLoading MP compositions from {input_path} ...")
        t0 = time.time()
        tern = load_ternaries(args.parquet, args.max_rows, cache_path=args.ox_cache)
        n_ox = sum(1 for t in tern if t["ox"] is not None)
        print(f"  {len(tern)} ternaries; oxidation states for {n_ox} "
              f"({100*n_ox/max(len(tern),1):.1f}%) in {time.time()-t0:.0f}s "
              f"[{_OX_TIMEOUTS} timed out at {_OX_TIMEOUT_S}s, "
              f"{_OX_SKIPPED_BIG} skipped >{_OX_MAX_ATOMS} atoms]")

    base = sum(1 for t in tern if t["icsd"]) / max(len(tern), 1)
    print(f"  ternary ICSD base rate: {100*base:.2f}%")

    # Evaluate the full MP population, but construct R2/R3 analog pools from
    # the ICSD-positive polymorph database rather than from the candidates.
    if args.candidates:
        reference_records = load_clean_references(args.json_dir, clean_all)
    else:
        reference_records = load_json_ternaries(args.json_dir)
    pools = build_class_references(reference_records)
    print("  R2/R3 references: ICSD-positive polymorph JSON database")
    print("  per-class ICSD-positive reference pool sizes:",
          {k: len(v) for k, v in sorted(pools.items())})

    print(f"\nEvaluating R1({args.r1_reference}) and R2/R3(per-class selfref) at HR={args.hr}% "
          f"{'(leave-self-out)' if args.loo else ''} ...")
    evaluate(tern, pools, args.hr, loo=args.loo,
             r1_reference=args.r1_reference,
             class_stoich_reference=class_stoich)

    # --- summary ---
    print("\n" + "=" * 64)
    ret, tp, prec, e, nev = ef(tern, base)
    print(f"R1nR2nR3 (all ternary): evaluated={nev} retained={ret} ICSD+={tp} "
          f"precision={prec:.3f} EF={e:.3f}   [manuscript: 2,034 / P0.580 / EF 1.76]")

    onhull = [t for t in tern if t["ehull"] is not None and t["ehull"] <= 0.001]
    ret, tp, prec, e, nev = ef(onhull, base)
    print(f"composite (+E_hull<=0.001): evaluated={nev} retained={ret} ICSD+={tp} "
          f"precision={prec:.3f} EF={e:.3f}   [manuscript: 1,376 / P0.650 / EF 1.97]")

    print("\nper-class enrichment (R2 and R3, vs per-class base rate):")
    for cls in sorted(pools):
        sub = [t for t in tern if t["chem_class"] == cls]
        brc = sum(1 for t in sub if t["icsd"]) / max(len(sub), 1)
        line = [f"  {cls:<22} n={len(sub)} base={100*brc:.1f}%"]
        for fid in ("R2", "R3"):
            ev = [t for t in sub if t[fid] is not None]
            r = sum(1 for t in ev if t[fid]); tpc = sum(1 for t in ev if t[fid] and t["icsd"])
            p = tpc / r if r else 0
            line.append(f"{fid}:ret={r},tp={tpc},EF={p/brc if brc else 0:.2f}")
        print(" ".join(line))

    # --- per-row eval table (the artifact that was missing) ---
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["composition", "chem_class", "icsd_positive", "energy_above_hull",
                    "ox_A", "ox_B", "ox_X", "pass_R1", "pass_R2", "pass_R3", "pass_R1R2R3",
                    "formula_pretty"])
        for t in tern:
            ox = t["ox"] or {}
            w.writerow([t["composition"], t["chem_class"], int(t["icsd"]), t["ehull"],
                        ox.get("A", ""), ox.get("B", ""), ox.get("X", ""),
                        _i(t["R1"]), _i(t["R2"]), _i(t["R3"]), _i(t["R123"]),
                        t.get("formula_pretty", t["composition"])])
    print(f"\nWrote per-row evaluation table: {args.out}")
    if not args.skip_figures:
        figure_script = HERE / "analysis_scripts" / "fig4_redraw.py"
        figure_dir = str(result_dir)
        print("\nGenerating Figure 4 redraw...")
        try:
            result = subprocess.run(
                [sys.executable, str(figure_script), str(Path(args.out).resolve()), figure_dir],
                check=False,
            )
            if result.returncode != 0:
                print(f"Figure 4 redraw failed with exit code {result.returncode}")
        except OSError as exc:
            print(f"Figure 4 redraw could not start: {exc}")
    print("Copy the summary block above back to chat; upload the CSV only if small.")


def _i(v):
    return "" if v is None else int(v)


if __name__ == "__main__":
    main()
