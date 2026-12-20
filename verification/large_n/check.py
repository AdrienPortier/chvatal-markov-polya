"""Checker of the two certificates of Section 6 (n >= 201).

Reads G(u, e, t) (exact rational coefficients) and computes all its
Bernstein coefficients on [0,1]^3 in exact arithmetic, by three successive
one-dimensional transforms b_p = sum_{i<=p} C(p,i)/C(d,i) c_i.  If they
are all > 0, then G > 0 on [0,1]^3.
Usage: python3 check.py [certificate ...]"""
import os, sys, time
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import certlib
from flint import fmpq

Z = fmpq(0)


def bern1(vec, d):
    w = [vec[i] / comb(d, i) for i in range(d + 1)]
    return [sum((comb(p, i) * w[i] for i in range(p + 1) if w[i] != 0), Z) for p in range(d + 1)]


def check(path):
    t0 = time.time()
    it = certlib.read(path)
    header = next(it)
    C = {}
    for r in it:
        a, b = r["c"].split("/") if "/" in r["c"] else (r["c"], "1")
        C[(r["i"], r["j"], r["k"])] = fmpq(int(a), int(b))
    du = max(i for i, _, _ in C); de = max(j for _, j, _ in C); dt = max(k for _, _, k in C)
    A = {}
    for (i, j, k), v in C.items():
        A.setdefault((i, j), [Z] * (dt + 1))[k] = v
    A = {key: bern1(vec, dt) for key, vec in A.items()}
    B = {}
    for i in range(du + 1):
        rows = {j: A[(i, j)] for j in range(de + 1) if (i, j) in A}
        for r_ in range(dt + 1) if rows else ():
            vec = [rows[j][r_] if j in rows else Z for j in range(de + 1)]
            for q, val in enumerate(bern1(vec, de)):
                B[(i, q, r_)] = val
    mn, bad, count = None, 0, 0
    for q in range(de + 1):
        for r_ in range(dt + 1):
            for val in bern1([B.get((i, q, r_), Z) for i in range(du + 1)], du):
                count += 1
                if val <= 0:
                    bad += 1
                if mn is None or val < mn:
                    mn = val
    ok = bad == 0
    sec = time.time() - t0
    print(f"{header['certificate']}: degrees (u,e,t)=({du},{de},{dt}) terms={len(C)} "
          f"Bernstein coefficients={count} nonpositive={bad} min={float(mn.p)/float(mn.q):.4g} "
          f"time={sec:.0f}s  {'VALID' if ok else 'FAILED'}")
    return dict(certificate=header["certificate"], paper=header["paper"], valid=ok,
                checked={"degrees": [du, de, dt], "terms": len(C), "bernstein_coefficients": count,
                         "nonpositive": bad, "min_coefficient": f"{float(mn.p)/float(mn.q):.6g}"},
                sha256=certlib.sha256(path), seconds=round(sec))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    paths = sys.argv[1:] or [os.path.join(here, "..", "certificates", f"large_n_{s}.jsonl.gz") for s in ("left", "right")]
    ok = True
    for p in paths:
        res = check(p)
        certlib.write_result(os.path.join(here, "..", "results", res["certificate"] + ".json"), **res)
        ok = ok and res["valid"]
    sys.exit(0 if ok else 1)
