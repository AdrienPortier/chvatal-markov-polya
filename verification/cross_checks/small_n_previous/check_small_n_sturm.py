"""Independent exact check of the small-n cases (second implementation).

For 3 <= n <= NMAX and every real theta >= 1 (eta = 1/theta in (0,1]) we check
   J(k) < 1  for k = ceil(kappa),     J(k) > 1 for k = floor(kappa) - 1,
kappa = n(2+eta)/(3(1+eta)), k' = n-1-k.

Independence from smalln.py:
 * J is built from the DISCRETE form (sum over s, l of p(s) pi_l sigma_{s-l}),
   not from the gamma/permutation form N(eta)/D(eta) used in smalln.py;
 * positivity on an interval is decided by certified root isolation
   (FLINT/Arb, arb_fmpz_poly_complex_roots) plus one exact evaluation,
   not by Bernstein coefficients;
 * the critical eta-intervals are recomputed from scratch.
All arithmetic deciding a sign is exact (integers / rationals); the root
isolation returns rigorous enclosures.
"""
import sys, time
from fractions import Fraction as Fr
from flint import fmpz_poly, fmpq, fmpq_poly, arb
from math import factorial

def lin(c0, c1):  # c0 + c1*eta, integer coefficients
    return fmpz_poly([c0, c1])

def G_poly(k, kp):
    """Integer polynomial G(eta) with sign(G) = sign(J-1) for eta >= 0.

    Discrete form (after cancelling the (1+eta) factors):
      J = Num/Den,
      Num = sum_{l,m} c_{l+m} * pi~_l * sigma~_m,
      Den = sum_s  e_s * pi~_s,
      e_s = prod_{i<s} (1+(i+1)eta)/(i+1),  c_s = e_s/(s+1),
      pi~_l   = prod_{r<l} (k-r)/(k+(k-r-1)eta),
      sigma~_m = prod_{r<m} (k'-r)/(k'+(k'-r)eta).
    Multiply by L = prod_{r<k}(k+(k-r-1)eta) * prod_{r<k'}(k'+(k'-r)eta) > 0
    and by M = (n)! to clear the 1/(i+1), 1/(s+1) denominators.
    """
    n = k + kp + 1
    # A_l = L_k * pi~_l ;  L_k = prod_{r<k} (k+(k-r-1)eta)
    fk = [lin(k, k - r - 1) for r in range(k)]
    suf = [fmpz_poly([1])] * (k + 1)
    for r in range(k - 1, -1, -1):
        suf[r] = suf[r + 1] * fk[r]
    A = []
    pre = 1
    for l in range(k + 1):
        A.append(suf[l] * pre)
        if l < k:
            pre *= (k - l)
    fkp = [lin(kp, kp - r) for r in range(kp)]
    sufp = [fmpz_poly([1])] * (kp + 1)
    for r in range(kp - 1, -1, -1):
        sufp[r] = sufp[r + 1] * fkp[r]
    B = []
    pre = 1
    for m in range(kp + 1):
        B.append(sufp[m] * pre)
        if m < kp:
            pre *= (kp - m)
    # E_s = prod_{i<s}(1+(i+1)eta) ; scale: e_s = E_s/s!, c_s = E_s/(s+1)!
    S = k + kp
    E = [fmpz_poly([1])]
    for i in range(S):
        E.append(E[-1] * lin(1, i + 1))
    M = factorial(S + 1)
    # Num * L * M
    num = fmpz_poly([0])
    for s in range(S + 1):
        inner = fmpz_poly([0])
        for l in range(max(0, s - kp), min(s, k) + 1):
            inner += A[l] * B[s - l]
        num += inner * E[s] * (M // factorial(s + 1))
    # Den * L * M : Den*L = L_k' * sum_s e_s * A_s
    Lkp = sufp[0]
    den = fmpz_poly([0])
    for s in range(k + 1):
        den += A[s] * E[s] * (M // factorial(s))
    den = den * Lkp
    return num - den

def eta_of(n, c):  # kappa(eta) = c  <=>  eta = (2n-3c)/(3c-n)
    return Fr(2 * n - 3 * c, 3 * c - n)

def positive_on(G, a, b):
    """True iff G > 0 on the closed interval [a,b] (a,b rationals), certified:
    exact evaluation at a and b, and rigorous isolation of all complex roots
    (FLINT arb_fmpz_poly_complex_roots) showing that no root can lie in [a,b]."""
    A, B = fmpq(a.numerator, a.denominator), fmpq(b.numerator, b.denominator)
    Q = fmpq_poly(G)
    if Q(A) <= 0 or Q(B) <= 0:
        return False
    aa, bb = arb(A), arb(B)
    for z, mult in G.complex_roots():
        if not z.imag.contains(0):
            continue                      # certainly non-real
        if z.real < aa or z.real > bb:    # certainly outside [a,b]
            continue
        return False                      # a root may lie in [a,b]
    return True

def critical_intervals(n):
    out = []
    for k in range(1, n - 1):
        kp = n - 1 - k
        # right: k = ceil(kappa)  <=>  k-1 < kappa <= k
        if 3 * (k - 1) > n or 3 * k > n:
            lo = eta_of(n, k) if 3 * k > n else None
            hi = eta_of(n, k - 1) if 3 * (k - 1) > n else Fr(10**9)
            if lo is not None:
                a, b = max(lo, Fr(0)), min(hi, Fr(1))
                if a <= b and b > 0:
                    out.append(('R', k, kp, a, b))
        # left: k = floor(kappa) - 1  <=>  k+1 <= kappa < k+2
        if 3 * (k + 1) > n:
            hi = eta_of(n, k + 1)
            lo = eta_of(n, k + 2) if 3 * (k + 2) > n else Fr(0)
            a, b = max(lo, Fr(0)), min(hi, Fr(1))
            if a <= b and b > 0:
                out.append(('L', k, kp, a, b))
    return out

if __name__ == '__main__':
    n1, n2 = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time(); tot = 0; fails = []
    for n in range(n1, n2 + 1):
        for side, k, kp, a, b in critical_intervals(n):
            G = G_poly(k, kp)
            P = G if side == 'L' else -G
            ok = positive_on(P, a, b)
            tot += 1
            if not ok:
                fails.append((side, n, k, str(a), str(b)))
        print('n=%d cumulative=%d fails=%d t=%.0fs' % (n, tot, len(fails), time.time() - t0), flush=True)
    print('DONE', n1, n2, 'checked', tot, 'fails', fails)
