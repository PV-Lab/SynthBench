"""Minimal pytest-compatible runner.

Supplies a ``pytest`` shim with ``pytest.approx`` so the test file
(tests/test_filters.py) can run unmodified in environments without pytest.
"""
from __future__ import annotations

import os
import sys
import traceback
from types import ModuleType

# ---- pytest shim ------------------------------------------------------------
class _Approx:
    def __init__(self, expected, rel=None, abs=None):
        self.expected = expected
        self.rel = rel if rel is not None else 1e-6
        self.abs_tol = abs

    def __eq__(self, other):
        try:
            if self.abs_tol is not None:
                return abs(other - self.expected) <= self.abs_tol
            return abs(other - self.expected) <= abs(self.expected) * self.rel + 1e-12
        except Exception:
            return False

    def __repr__(self):
        return f"approx({self.expected}, rel={self.rel})"


def _approx(expected, rel=None, abs=None):
    return _Approx(expected, rel=rel, abs=abs)


def _raises(exc):
    class _Ctx:
        def __enter__(self_inner): return self_inner
        def __exit__(self_inner, t, v, tb):
            if t is None: raise AssertionError(f"DID NOT RAISE {exc}")
            return issubclass(t, exc)
    return _Ctx()


pytest_shim = ModuleType("pytest")
pytest_shim.approx = _approx
pytest_shim.raises = _raises
sys.modules.setdefault("pytest", pytest_shim)

# ---- runner ----------------------------------------------------------------
ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
TESTS_DIR = os.path.join(ROOT, "tests")
if TESTS_DIR not in sys.path:
    sys.path.insert(0, TESTS_DIR)


def discover_and_run():
    test_files = sorted([f for f in os.listdir(TESTS_DIR)
                         if f.startswith("test_") and f.endswith(".py")])
    passed, failed = 0, []
    for tf in test_files:
        modname = tf[:-3]
        mod = __import__(modname)
        tests = [(name, obj) for name, obj in vars(mod).items()
                 if name.startswith("test_") and callable(obj)]
        for name, fn in tests:
            try:
                fn()
                print(f"  PASS  {modname}.{name}")
                passed += 1
            except Exception as err:
                tb = traceback.format_exc(limit=2)
                print(f"  FAIL  {modname}.{name}: {err}")
                failed.append((f"{modname}.{name}", err, tb))
    total = passed + len(failed)
    print()
    print(f"Result: {passed}/{total} passed, {len(failed)} failed")
    for name, err, tb in failed:
        print(f"\n--- FAIL DETAIL: {name} ---")
        print(tb)
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(discover_and_run())
