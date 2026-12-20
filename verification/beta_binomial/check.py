"""Checker of the certificate for the beta-binomial branch, 0 < rho < 1, all n >= 3.

Independently of the search, it (1) recomputes the list of cases (k, r, side)
and their initial boxes, (2) checks that the listed boxes are exactly the
leaves of a bisection of each initial box (so that they cover it), and
(3) re-evaluates the interval enclosure on every leaf and checks its verdict.
Usage: python3 check.py [certificate]"""
import os, sys, time
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import certlib
from sign import certify, cases, initial_box, split, TooWide


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "certificates", "beta_binomial.jsonl.gz")
    t0 = time.time()
    it = certlib.read(path)
    header = next(it)
    groups = defaultdict(list)
    for r in it:
        groups[(r["k"], r["r"], r["side"])].append((tuple(tuple(b) for b in r["box"]), r["verdict"]))
    expected = [(k, r, s) for k, r in cases() for s in ("left", "right")]
    errors = []
    if set(groups) != set(expected):
        errors.append("certified cases differ from the cases of the proof")
    counts = defaultdict(int)
    max_depth = 0
    max_depth_by_domain = defaultdict(int)
    for k, r, side in expected:
        dom = "k,r>=52" if k == 0 and r == 0 else ("k>=52,r<52" if k == 0 else "k<52")
        sign = 1 if side == "left" else -1
        stack = [(initial_box(k, r, sign), 0)]
        for box, verdict in groups.get((k, r, side), []):
            if not stack:
                errors.append(f"k={k} r={r} {side}: extra box"); break
            cur, depth = stack.pop()
            while cur != box:
                inside = all(c[0] <= b[0] and b[1] <= c[1] for c, b in zip(cur, box))
                if not inside:
                    errors.append(f"k={k} r={r} {side}: box out of bisection order"); break
                lower, upper = split(cur)
                stack.append((upper, depth + 1))
                cur = lower
                depth += 1
            if cur != box:
                break
            try:
                v = certify(box, k, r, sign)
            except TooWide:
                v = None
            if v != verdict:
                errors.append(f"k={k} r={r} {side}: verdict {verdict} not confirmed on {box}"); break
            counts[(side, verdict)] += 1
            if depth > max_depth:
                max_depth = depth
            if depth > max_depth_by_domain[dom]:
                max_depth_by_domain[dom] = depth
        if stack:
            errors.append(f"k={k} r={r} {side}: initial box not covered")
    ok = not errors
    sec = time.time() - t0
    print(f"{header['certificate']}: cases={len(expected)} signed boxes left={counts[('left','signed')]} "
          f"right={counts[('right','signed')]} empty boxes={counts[('left','empty')]+counts[('right','empty')]} "
          f"max_depth={max_depth} errors={len(errors)} time={sec:.1f}s  {'VALID' if ok else 'FAILED'}")
    for e in errors[:10]:
        print("  ", e)
    return dict(certificate=header["certificate"], paper=header["paper"], valid=ok,
                checked={"cases": len(expected),
                         "signed_boxes": {"left": counts[("left", "signed")], "right": counts[("right", "signed")]},
                         "empty_boxes": {"left": counts[("left", "empty")], "right": counts[("right", "empty")]},
                         "max_bisection_depth": max_depth,
                         "max_bisection_depth_by_domain": dict(max_depth_by_domain)},
                errors=errors[:10], sha256=certlib.sha256(path), seconds=round(sec))


if __name__ == "__main__":
    res = main()
    certlib.write_result(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", res["certificate"] + ".json"), **res)
    sys.exit(0 if res["valid"] else 1)
