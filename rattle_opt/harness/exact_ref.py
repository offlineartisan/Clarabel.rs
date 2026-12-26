#!/usr/bin/env python3
"""Two-reference accuracy and compatibility audit against exact Q (fractions.Fraction)."""
import argparse
import hashlib
import json
import struct
from fractions import Fraction


def bits_to_f64(b: int) -> float:
    return struct.unpack("<d", struct.pack("<Q", b))[0]


def ulp_diff(b1: int, b2: int) -> int:
    f1, f2 = bits_to_f64(b1), bits_to_f64(b2)
    if f1 == f2:
        return 0
    s1 = b1 if b1 < (1 << 63) else -(b1 ^ (1 << 63))
    s2 = b2 if b2 < (1 << 63) else -(b2 ^ (1 << 63))
    # Map IEEE-754 sign-magnitude to ordered signed integers
    def ordered(u: int) -> int:
        if u & (1 << 63):
            return -(u & ((1 << 63) - 1))
        return u
    return abs(ordered(b1) - ordered(b2))


def exact_csc_axpby_t(case: dict) -> list[Fraction]:
    n = case["n"]
    a = Fraction(bits_to_f64(case["a_bits"]))
    b = Fraction(bits_to_f64(case["b_bits"]))
    colptr = case["colptr"]
    rowval = case["rowval"]
    nzval = [Fraction(bits_to_f64(u)) for u in case["nzval_bits"]]
    x = [Fraction(bits_to_f64(u)) for u in case["x_bits"]]
    y0 = [Fraction(bits_to_f64(u)) for u in case["y0_bits"]]

    out = []
    for j in range(n):
        acc = Fraction(0)
        for k in range(colptr[j], colptr[j + 1]):
            acc += nzval[k] * x[rowval[k]]
        out.append(b * y0[j] + a * acc)
    return out


def digest_bits(cases: list[dict], key: str) -> str:
    h = hashlib.sha256()
    for c in cases:
        for u in c[key]:
            h.update(struct.pack("<Q", u))
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("upstream_json")
    ap.add_argument("candidate_json", nargs="?")
    args = ap.parse_args()

    with open(args.upstream_json) as f:
        up_cases = json.load(f)
    cand_cases = None
    if args.candidate_json:
        with open(args.candidate_json) as f:
            cand_cases = json.load(f)

    print(f"Frozen upstream oracle SHA-256: {digest_bits(up_cases, 'y_native_bits')}")
    if cand_cases is not None:
        print(f"Candidate native SHA-256:       {digest_bits(cand_cases, 'y_native_bits')}")
        print(f"Rattle base SHA-256:            {digest_bits(cand_cases, 'y_rattle_base_bits')}")
        print(f"Rattle opt SHA-256:             {digest_bits(cand_cases, 'y_rattle_opt_bits')}")

    total = 0
    differ_vs_up = 0
    closer = 0
    farther = 0
    tied = 0
    worst_up_err = Fraction(0)
    worst_cand_err = Fraction(0)
    worst_ropt_err = Fraction(0)
    worst_compat_diff = 0.0
    worst_compat_ulp = 0
    worst_compat_rec = None
    worst_cand_rec = None

    for idx, up in enumerate(up_cases):
        exact = exact_csc_axpby_t(up)
        cand = cand_cases[idx] if cand_cases is not None else up
        assert up["name"] == cand["name"] and up["n"] == cand["n"]
        for j in range(up["n"]):
            total += 1
            q_ref = exact[j]
            u_bits = up["y_native_bits"][j]
            c_bits = cand["y_native_bits"][j]
            o_bits = cand["y_rattle_opt_bits"][j]

            u_f = bits_to_f64(u_bits)
            c_f = bits_to_f64(c_bits)
            o_f = bits_to_f64(o_bits)

            e_u = abs(Fraction(u_f) - q_ref)
            e_c = abs(Fraction(c_f) - q_ref)
            e_o = abs(Fraction(o_f) - q_ref)

            if e_u > worst_up_err:
                worst_up_err = e_u
            if e_c > worst_cand_err:
                worst_cand_err = e_c
                worst_cand_rec = (up["name"], j, float(q_ref), u_f, c_f, float(e_u), float(e_c))
            if e_o > worst_ropt_err:
                worst_ropt_err = e_o

            if u_bits != c_bits:
                differ_vs_up += 1
                diff = abs(c_f - u_f)
                ud = ulp_diff(u_bits, c_bits)
                if diff > worst_compat_diff or ud > worst_compat_ulp:
                    if diff > worst_compat_diff:
                        worst_compat_diff = diff
                    if ud > worst_compat_ulp:
                        worst_compat_ulp = ud
                        worst_compat_rec = (up["name"], j, float(q_ref), u_f, c_f, ud, diff)
            if e_c < e_u:
                closer += 1
            elif e_c > e_u:
                farther += 1
            else:
                tied += 1

    print(f"Total outputs audited against exact Q: {total}")
    print(f"Upstream max |y - Q|:    {float(worst_up_err):.6e}")
    print(f"Candidate max |y - Q|:   {float(worst_cand_err):.6e}")
    print(f"Rattle-opt max |y - Q|:  {float(worst_ropt_err):.6e}")
    if cand_cases is not None:
        print(
            f"Compatibility vs upstream: {differ_vs_up}/{total} differ, "
            f"max_abs={worst_compat_diff:.6e}, max_ulp={worst_compat_ulp}"
        )
        print(f"Accuracy vs exact Q: closer={closer}, farther={farther}, tied={tied}")
        if worst_compat_rec:
            print(f"Worst compat case (case, col, Q, upstream, candidate, ulp, abs): {worst_compat_rec}")
        if worst_cand_rec:
            print(f"Worst candidate error vs Q (case, col, Q, upstream, candidate, err_up, err_cand): {worst_cand_rec}")


if __name__ == "__main__":
    main()
