"""Generator of the certificate for Appendix A (3 <= n <= 200, theta >= 1).
For every critical (n, k, side, eta-interval) it bisects the interval until
the Bernstein test succeeds on every piece, and writes the pieces in
depth-first order.  Usage: python3 generate.py [nmin nmax [output]]"""
import os, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import certlib
from poly import target, critical, bernstein_positive, MAX_DEPTH

HEADER = dict(
    certificate="small_n",
    paper="Appendix A, Theorem 'Small sample sizes' (hypergeometric case, 3 <= n <= 200, all real theta >= 1)",
    claim="For every critical (n, k, side), the polynomial D - N (right) or N - D (left) of Appendix A "
          "is positive on each listed eta-interval: positive values at both ends and nonnegative "
          "Bernstein coefficients.",
    record="n, k, side ('left'|'right'), eta = [lo, hi] (exact rationals). The pieces of each "
           "critical interval are listed in depth-first order of the bisection at midpoints.",
)


def leaves(P, a, b, depth=0):
    if bernstein_positive(P, a, b):
        return [(a, b)]
    if depth >= MAX_DEPTH:
        raise RuntimeError("unresolved")
    m = (a + b) / 2
    return leaves(P, a, m, depth + 1) + leaves(P, m, b, depth + 1)


def one_n(n):
    recs = []
    for k, side, (a, b) in critical(n):
        P = target(n, k, side)
        for lo, hi in leaves(P, a, b):
            recs.append({"n": n, "k": k, "side": side, "eta": [certlib.q2s(lo), certlib.q2s(hi)]})
    return n, recs


def main():
    nmin, nmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (3, 200)
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[3] if len(sys.argv) > 3 else os.path.join(here, "..", "certificates", "small_n.jsonl.gz")
    t0 = time.time()
    out = certlib.Writer(path, n_range=[nmin, nmax], **HEADER)
    ns = list(range(nmax, nmin - 1, -1))          # large n first (slowest)
    res = {}
    with Pool() as pool:
        for n, recs in pool.imap_unordered(one_n, ns):
            res[n] = recs
            print(f"n={n} pieces={len(recs)} t={time.time()-t0:.0f}s", flush=True)
    crit = 0
    for n in range(nmin, nmax + 1):
        crit += len(critical(n))
        for r in res[n]:
            out.write(r)
    out.close()
    print(f"critical intervals={crit} records={out.n} time={time.time()-t0:.0f}s -> {path}")


if __name__ == "__main__":
    main()
