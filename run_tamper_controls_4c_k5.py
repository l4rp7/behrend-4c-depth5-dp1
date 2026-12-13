#!/usr/bin/env python3
"""run_tamper_controls_4c_k5.py — 14/14 positive + adversarial negative tamper control suite
for cert_dp1_k5_n120000.json, verifying both our independent verifier (verify_behrend_4c_k5.py)
and the unmodified upstream Kaw2026 verifier (/tmp/behrend4c/verify_dp1.py when present).
"""

import copy
import json
import os
import sys
import time

sys.dont_write_bytecode = True

import verify_behrend_4c_k5 as v_ours


def run_suite(cert_path, target="2.5856851036", only_filter=None):
    t0 = time.time()
    with open(cert_path, "r", encoding="utf-8") as fh:
        base = json.load(fh)

    v_up = None
    if os.path.exists("/tmp/behrend4c/verify_dp1.py"):
        sys.path.insert(0, "/tmp/behrend4c")
        import verify_dp1 as v_up

    def mutate(fn):
        c = copy.deepcopy(base)
        fn(c)
        return c

    cases = [
        ("POS_01_valid_baseline", base, target, True),
        ("NEG_02_tight_target_below_exact", base, "2.5856851035", False),
        ("NEG_03_bump_lambda_by_1e-9", mutate(lambda j: j.__setitem__("lambda", "560302980/1000000000")), target, False),
        ("NEG_04_notch_disabled_ablation", mutate(lambda j: j.__setitem__("notch", "none")), target, False),
        ("NEG_05_tamper_M_critical_endpoint_119144R", mutate(lambda j: j["D"].__setitem__(119144, j["D"][119144] + 10**8)), target, False),
        ("NEG_06_tamper_M_low_zone_endpoint_10L", mutate(lambda j: j["A"].__setitem__(10, j["A"][10] + 10**8)), target, False),
        ("NEG_07_cut0_slope_nonpositive", mutate(lambda j: j["cuts"][0].__setitem__(1, "-1/10")), target, False),
        ("NEG_08_cut1_U0_negative", mutate(lambda j: j["cuts"][1].__setitem__(0, "-1/2")), target, False),
        ("NEG_09_cut2_Uquarter_exceeds_half", mutate(lambda j: j["cuts"][2].__setitem__(0, "1/10")), target, False),
        # (N0) isolated: c=1/5, s=3/5 gives U(0)=beta'=7/20 > 1/4 while U(1/4)=1/2 <= 1/2!
        ("NEG_10_cut5_N0_violated_beta_gt_quarter", mutate(lambda j: j["cuts"].__setitem__(5, ["1/5", "3/5"])), target, False),
        ("NEG_11_nonpositive_A_entry", mutate(lambda j: j["A"].__setitem__(0, 0)), target, False),
        ("NEG_12_float_lambda_rejected", mutate(lambda j: j.__setitem__("lambda", 0.560302979)), target, False),
        ("NEG_13_wrong_K_mismatch", mutate(lambda j: j.__setitem__("K", 4)), target, False),
        ("NEG_14_corrupt_F1_scaling", mutate(lambda j: j.__setitem__("F1", j["F1"] * 2)), target, False),
    ]

    if only_filter:
        cases = [c for c in cases if only_filter in c[0]]

    passed = 0
    total = len(cases)
    print(f"=== TAMPER CONTROL SUITE ({total} CONTROLS) ===")
    for name, cert_obj, tgt, expected in cases:
        ok1, msg1 = v_ours.verify_certificate_dict(cert_obj, tgt)
        match1 = (ok1 == expected)
        up_note = ""
        match2 = True
        if v_up is not None:
            ok2, msg2 = v_up.verify(cert_obj, tgt)
            match2 = (ok2 == expected)
            up_note = f" | upstream_verify_dp1={'MATCH' if match2 else 'MISMATCH'}({ok2})"
        status = "PASS" if (match1 and match2) else "FAIL"
        if status == "PASS":
            passed += 1
        print(f"  [{status}] {name:42s}: expected={str(expected):5s} got={str(ok1):5s}{up_note}")
        print(f"         detail: {msg1[:140]}")

    print(f"\nCONTROL SUMMARY: {passed}/{total} passed in {time.time() - t0:.2f}s")
    assert passed == total, f"Only {passed}/{total} controls passed!"


if __name__ == "__main__":
    cert_file = sys.argv[1] if len(sys.argv) > 1 else "cert_dp1_k5_n120000.json"
    flt = sys.argv[2] if len(sys.argv) > 2 else None
    run_suite(cert_file, only_filter=flt)
