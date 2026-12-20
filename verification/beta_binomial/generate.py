"""Generator of the certificate for the beta-binomial law with 0 < rho < 1 (all n >= 3).

Searches, by bisection, a cover of every parameter domain by boxes on which
the interval enclosure of nrF has the required strict sign (or which contain
no admissible parameter), and writes the leaves in depth-first order.
Usage: python3 generate.py [output.jsonl.gz]
"""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import certlib
from sign import certify, cases, initial_box, split, TooWide, CUTOFF

HEADER = dict(
    certificate="beta_binomial",
    paper="Section 7, Lemma 'Exact interval certificate' (beta-binomial law, 0 < rho < 1, all n >= 3)",
    claim="On every leaf box, the exact dyadic interval enclosure of nrF (finite sums up to L = 52 "
          "plus the explicit tail bounds) has the strict sign required on the left (> 0, -2 <= delta <= -1) "
          "or on the right (< 0, 0 <= delta <= 1), or the box contains no admissible parameter.",
    record="k, r (0 means >= 52), side ('left'|'right'), box = [[lo,hi]] x 3 for (z, y, delta) "
           "in units of 2^-40, verdict ('signed'|'empty'). Leaves of each case are listed in "
           "depth-first order of the deterministic bisection.",
)


def run(k, r, sign, out):
    todo = [(initial_box(k, r, sign), 0)]
    counts = {"signed": 0, "empty": 0}
    max_depth = 0
    side = "left" if sign > 0 else "right"
    while todo:
        box, depth = todo.pop()
        try:
            v = certify(box, k, r, sign)
        except TooWide:
            v = None
        if v:
            counts[v] += 1
            if depth > max_depth:
                max_depth = depth
            out.write({"k": k, "r": r, "side": side, "box": [list(b) for b in box], "verdict": v})
            continue
        if depth >= 30:
            raise RuntimeError(f"unresolved box k={k} r={r} side={side} box={box}")
        lower, upper = split(box)
        todo.append((upper, depth + 1))
        todo.append((lower, depth + 1))
    return counts, max_depth


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "certificates", "beta_binomial.jsonl.gz")
    t0 = time.time()
    out = certlib.Writer(path, **HEADER)
    tot = {}
    max_depth = 0
    for k, r in cases():
        for sign in (1, -1):
            c, d = run(k, r, sign, out)
            if d > max_depth:
                max_depth = d
            key = ("k,r>=52" if k == 0 and r == 0 else "k>=52,r<52" if k == 0 else "k<52") + (" left" if sign > 0 else " right")
            for v in c:
                tot.setdefault(key, {"signed": 0, "empty": 0, "max_depth": 0})[v] += c[v]
            if d > tot[key]["max_depth"]:
                tot[key]["max_depth"] = d
    out.close()
    for key, c in tot.items():
        print(f"{key:18s} signed={c['signed']:5d} empty={c['empty']:4d} max_depth={c['max_depth']:2d}")
    print(f"records={out.n}  max_depth={max_depth}  time={time.time() - t0:.0f}s  -> {path}")


if __name__ == "__main__":
    main()
