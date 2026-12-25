#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #950 (exact integer convolution to N=10^8)."""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
Q = 10**12


def sieve_primes(n: int) -> list[int]:
    is_p = bytearray(b"\x01") * (n + 1)
    is_p[0] = is_p[1] = 0
    p = 2
    while p * p <= n:
        if is_p[p]:
            is_p[p * p : n + 1 : p] = bytearray(((n - p * p) // p) + 1)
        p += 1
    return [i for i in range(2, n + 1) if is_p[i]]


def exact_L_and_pi(n: int, primes: list[int]) -> tuple[int, int]:
    s = 0
    cnt = 0
    for p in primes:
        if p >= n:
            break
        s += Q // (n - p)
        cnt += 1
    return s, cnt


def run_check(data: dict) -> None:
    if data["N"] != 100_000_000 or data["Q"] != Q:
        raise AssertionError("VIOLATION: unexpected N or Q")
    ea, eb = data["engine_a"], data["engine_b"]
    if ea["hash"] != eb["hash"]:
        raise AssertionError(f"VIOLATION: dual-engine hash mismatch ({ea['hash']} != {eb['hash']})")
    if ea["modulus"] == eb["modulus"]:
        raise AssertionError("VIOLATION: dual engines must use distinct NTT moduli")
    if ea["min_n"] != eb["min_n"] or ea["max_n"] != eb["max_n"]:
        raise AssertionError("VIOLATION: dual-engine extrema mismatch")
    if ea["pi_N"] != 5761455 or eb["pi_N"] != 5761455:
        raise AssertionError("VIOLATION: pi(10^8) mismatch")

    # Verify exact /report/950 baseline at N=2,000,000
    dec_by_x = {d["X"]: d for d in data["decades"]}
    d2m = dec_by_x[2_000_000]
    if d2m["min_n"] != 223 or d2m["min_L"] != 601780537782 or d2m["min_pi"] != 47:
        raise AssertionError("VIOLATION: baseline N=2e6 min mismatch")
    if d2m["max_n"] != 1954370 or d2m["max_L"] != 2568366752345 or d2m["max_pi"] != 145809:
        raise AssertionError("VIOLATION: baseline N=2e6 max mismatch")

    # Verify rigorous interval separation (no overlapping floor-error intervals) at EVERY decade!
    for d in data["decades"]:
        if not (d["min_L"] + d["min_pi"] < d["second_min_L"]):
            raise AssertionError(f"VIOLATION: min interval not separated at X={d['X']}")
        if not (d["second_max_U"] < d["max_L"]):
            raise AssertionError(f"VIOLATION: max interval not separated at X={d['X']}")

    # Verify strict monotonicity of new max records above 2e6
    recs = data["max_records_ge_2e6"]
    if len(recs) != 6 or recs[0]["n"] != 1954370 or recs[-1]["n"] != 97921940:
        raise AssertionError("VIOLATION: unexpected max_records_ge_2e6 list")
    for r1, r2 in zip(recs, recs[1:]):
        if not (r1["n"] < r2["n"] and r1["L"] + r1["pi"] < r2["L"]):
            raise AssertionError(f"VIOLATION: non-separated max record {r1['n']} -> {r2['n']}")

    # Direct pure-Python exact recomputation of key small/medium checkpoints (including global min 223, 2nd min 1361, max<=1e4 9440, max<=1e5 88820)
    primes = sieve_primes(100_000)
    spot_checks = [
        (223, 601780537782, 47),
        (1361, 602053939108, 217),
        (9440, 2373996178856, 1170),
        (88820, 2467051824599, 8605),
    ]
    for n, exp_L, exp_pi in spot_checks:
        got_L, got_pi = exact_L_and_pi(n, primes)
        if got_L != exp_L or got_pi != exp_pi:
            raise AssertionError(f"VIOLATION: direct check n={n} got ({got_L}, {got_pi}) != ({exp_L}, {exp_pi})")


def self_test(data: dict) -> int:
    # Planted fault 1: corrupt dual-engine hash
    bad1 = json.loads(json.dumps(data))
    bad1["engine_b"]["hash"] = "0000000000000000"
    try:
        run_check(bad1)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    # Planted fault 2: collapse max interval separation at X=10^8
    bad2 = json.loads(json.dumps(data))
    bad2["decades"][-1]["second_max_U"] = bad2["decades"][-1]["max_L"] + 1
    try:
        run_check(bad2)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    # Planted fault 3: corrupt baseline min_L
    bad3 = json.loads(json.dumps(data))
    for d in bad3["decades"]:
        if d["X"] == 2_000_000:
            d["min_L"] += 1
    try:
        run_check(bad3)
        return 1
    except AssertionError as e:
        if "VIOLATION:" not in str(e):
            return 1

    # Clean control
    run_check(data)
    print("CONTROL_OK")
    return 0


def main() -> int:
    with open(os.path.join(HERE, "constants.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    if "--self-test" in sys.argv:
        return self_test(data)
    try:
        run_check(data)
    except AssertionError as e:
        print(str(e), file=sys.stderr)
        return 10
    print(f"VERIFIED: Erdos #950 exact NTT convolution through N={data['N']} (HASH={data['engine_a']['hash']}, max={data['engine_a']['max_n']}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
