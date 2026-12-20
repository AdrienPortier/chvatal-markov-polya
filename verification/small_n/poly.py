"""Shared definitions for the certificate of Appendix A (3 <= n <= 200).

J_k = N(eta)/D(eta) (gamma form of the cell identity, Appendix A), with
eta = 1/theta in (0,1], k' = n-1-k, and kappa = n(2+eta)/(3(1+eta)).
Right inequality: J_k < 1 for k = ceil(kappa), i.e. D - N > 0.
Left inequality : J_k > 1 for k = floor(kappa) - 1, i.e. N - D > 0.
"""
from fractions import Fraction
from math import comb, factorial
from flint import fmpq_poly, fmpq

MAX_DEPTH = 12


def lin(c, d):
    return fmpq_poly([fmpq(c), fmpq(d)])


def ND(k, kp):
    A = [fmpq_poly([1])]
    for i in range(k):
        A.append(A[-1] * lin(k, i))
    B = [fmpq_poly([1])]
    for i in range(kp):
        B.append(B[-1] * lin(kp, i + 1))
    Cc = [fmpq_poly([1])]
    for i in range(k + kp):
        Cc.append(Cc[-1] * lin(1, i + 1))
    N = fmpq_poly([0])
    for a in range(k + 1):
        for c in range(kp + 1):
            w = fmpq(comb(k, a) * comb(kp, c) * factorial(a) * factorial(c), factorial(a + c + 1))
            N += A[k - a] * B[kp - c] * Cc[a + c] * w
    D = fmpq_poly([1])
    for i in range(1, k + 1):
        D *= lin(k + 1, i)
    for i in range(1, kp + 1):
        D *= lin(kp, i)
    return N, D


def target(n, k, side):
    """The polynomial that must be positive."""
    N, D = ND(k, n - 1 - k)
    return D - N if side == "right" else N - D


def eta_of(n, c):
    """eta such that kappa(eta) = c."""
    return Fraction(2 * n - 3 * c, 3 * c - n)


def critical(n):
    """All (k, side, [lo, hi]) with 1 <= k <= n-2: the closed eta-intervals,
    inside [0, 1], on which k = ceil(kappa) (right) or k = floor(kappa) - 1
    (left).  (k = n-1 needs no check: Q_n = 1 > Q_{n-1}.)"""
    out = []
    klo, khi = Fraction(n, 2), Fraction(2 * n, 3)   # kappa over eta in [1, 0]
    for k in range(1, n - 1):
        # right: kappa in (k-1, k]
        a, b = max(Fraction(k - 1), klo), min(Fraction(k), khi)
        if a < b or (a == b == k):
            out.append((k, "right", (eta_of(n, b), eta_of(n, a))))
        # left: kappa in [k+1, k+2)
        a, b = max(Fraction(k + 1), klo), min(Fraction(k + 2), khi)
        if a < b or (a == b == k + 1):
            out.append((k, "left", (eta_of(n, b), eta_of(n, a))))
    return out


def bernstein_positive(P, a, b):
    """Exact sufficient test for P > 0 on [a, b]: P(a) > 0, P(b) > 0 and all
    Bernstein coefficients of P on [a, b] are >= 0."""
    a, b = fmpq(a.numerator, a.denominator), fmpq(b.numerator, b.denominator)
    if P(a) <= 0 or P(b) <= 0:
        return False
    Q = P(fmpq_poly([a, b - a]))   # t in [0, 1]
    d = Q.degree()
    w = [Q[j] / comb(d, j) for j in range(d + 1)]
    for i in range(d + 1):
        s = fmpq(0)
        for j in range(i + 1):
            if w[j] != 0:
                s += comb(i, j) * w[j]
        if s < 0:
            return False
    return True
