"""Checker of the certificate for Appendix A (3 <= n <= 200).

Independently of the search, it (1) recomputes the list of critical
(n, k, side, eta-interval), (2) checks that the listed pieces are exactly
the leaves of a bisection of each critical interval, and (3) re-runs the
exact Bernstein test on every piece.
Usage: python3 check.py [certificate]"""
import os, sys, time
from collections import defaultdict
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import certlib
from poly import target, critical, bernstein_positive


def check_n(args):
    n, recs = args
    groups = defaultdict(list)
    for r in recs:
        groups[(r["k"], r["side"])].append((Fraction(r["eta"][0]), Fraction(r["eta"][1])))
    crit = critical(n)
    if sorted((k, s) for k, s, _ in crit) != sorted(groups):
        return n, f"n={n}: certified cases differ from the critical cases", 0
    pieces = 0
    for k, side, (a, b) in crit:
        P = target(n, k, side)
        stack = [(a, b)]
        for lo, hi in groups[(k, side)]:
            if not stack:
                return n, f"n={n} k={k} {side}: extra piece", pieces
            cur = stack.pop()
            while cur != (lo, hi):
                if not (cur[0] <= lo and hi <= cur[1]) or cur[0] == cur[1]:
                    return n, f"n={n} k={k} {side}: piece {lo},{hi} not in bisection order", pieces
                m = (cur[0] + cur[1]) / 2
                stack.append((m, cur[1]))
                cur = (cur[0], m)
            if not bernstein_positive(P, lo, hi):
                return n, f"n={n} k={k} {side}: Bernstein test fails on [{lo},{hi}]", pieces
            pieces += 1
        if stack:
            return n, f"n={n} k={k} {side}: interval not covered", pieces
    return n, None, pieces


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "certificates", "small_n.jsonl.gz")
    t0 = time.time()
    it = certlib.read(path)
    header = next(it)
    byn = defaultdict(list)
    for r in it:
        byn[r["n"]].append(r)
    errors, pieces = [], 0
    nmin, nmax = header["n_range"]
    ns = list(range(nmin, nmax + 1))
    missing = [n for n in ns if n not in byn]
    with Pool() as pool:
        for n, err, p in pool.imap_unordered(check_n, [(n, byn[n]) for n in sorted(ns, reverse=True)]):
            pieces += p
            if err:
                errors.append(err)
    ncrit = sum(len(critical(n)) for n in ns)
    ok = not errors and not missing and (nmin, nmax) == (3, 200)
    print(f"{header['certificate']}: n={nmin}..{nmax} critical intervals={ncrit} pieces={pieces} errors={len(errors)} "
          f"time={time.time()-t0:.0f}s  {'VALID' if ok else 'FAILED'}")
    for e in errors[:10]:
        print("  ", e)
    return dict(certificate=header["certificate"], paper=header["paper"], valid=ok,
                checked={"n_range": [nmin, nmax], "critical_intervals": ncrit, "pieces": pieces}, errors=errors[:10],
                sha256=certlib.sha256(path), seconds=round(time.time() - t0))


if __name__ == "__main__":
    res = main()
    certlib.write_result(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", res["certificate"] + ".json"), **res)
    sys.exit(0 if res["valid"] else 1)
