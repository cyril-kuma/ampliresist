#!/usr/bin/env python3
"""Control-ID contract: one list (assets/resources/control_ids.txt), trimmed ids.

    python3 tests/test_controls.py
The R side is checked by tests/test_controls.R against the same file.
"""
import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("validate_cohort", HERE / "validate_cohort.py")
vc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vc)

fails = 0


def check(ok, msg):
    global fails
    print(("  PASS  " if ok else "  FAIL  ") + msg)
    fails += 0 if ok else 1


check(vc.CONTROL_IDS >= {"PC", "NC", "KH2", "Control_HB3", "Control_Dd2"},
      "list is read from control_ids.txt and holds PC, NC, KH2, HB3, Dd2")
check(vc.base_id("PC ") == "PC", "base_id trims a trailing space ('PC ' -> 'PC')")
check(vc.base_id("PC__RUN_1") == "PC", "base_id strips the __<run> suffix")
check(vc.is_control("PC ") and vc.is_control("NC__RUN_2"), "'PC ' and 'NC__RUN_2' are controls")
check(not vc.is_control("S001"), "a field sample is not a control")
check(vc.kh2_controls(["PC ", "S001", "NC", "KH2__RUN_1"]) == {"KH2"},
      "only KH2 is expected to call C580Y; PC's identity is not asserted")
check(vc.kh2_controls(["PC ", "S001", "NC"]) == set(), "no KH2 -> empty set")
print("RESULT:", "ALL PASSED" if not fails else f"{fails} FAILED")
sys.exit(1 if fails else 0)
