"""Exact dyadic interval enclosure of the scaled sign expression nrF of
Section "Weak reinforcement for all sample sizes" of the paper.

Endpoints are integers, representing multiples of 2^-40.  Every operation
rounds outward with exact integer floor/ceiling division.  The magnitude
limits of the original 64/128-bit implementation are kept (TooWide forces
a subdivision), so that the search produces exactly the same boxes.
"""
SCALE = 1 << 40
CUTOFF = 52
I64_MIN, I64_MAX = -(1 << 63), (1 << 63) - 1


class TooWide(Exception):
    """Magnitude or rounding failure: the box must be subdivided."""


def narrow(v):
    if v < I64_MIN or v > I64_MAX:
        raise TooWide
    return v


def fq(num, den):
    if den <= 0:
        raise TooWide
    return num // den


def cq(num, den):
    return -fq(-num, den)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("empty interval")
        self.lo = lo
        self.hi = hi

    def __add__(a, b):
        return Iv(narrow(a.lo + b.lo), narrow(a.hi + b.hi))

    def __sub__(a, b):
        return Iv(narrow(a.lo - b.hi), narrow(a.hi - b.lo))

    def __neg__(a):
        return Iv(narrow(-a.hi), narrow(-a.lo))

    def __mul__(a, b):
        if isinstance(b, int):
            if b < 0:
                return Iv(narrow(a.hi * b), narrow(a.lo * b))
            return Iv(narrow(a.lo * b), narrow(a.hi * b))
        e = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return Iv(narrow(fq(min(e), SCALE)), narrow(cq(max(e), SCALE)))

    __rmul__ = __mul__

    def __truediv__(a, b):
        if isinstance(b, int):
            return Iv(narrow(fq(a.lo, b)), narrow(cq(a.hi, b)))
        if b.lo <= 0:
            raise TooWide
        return Iv(narrow(fq(a.lo * SCALE, b.lo if a.lo < 0 else b.hi)),
                  narrow(cq(a.hi * SCALE, b.hi if a.hi < 0 else b.lo)))


def C(v):
    """The constant integer v."""
    x = narrow(v * SCALE)
    return Iv(x, x)


def rational(p, q):
    return Iv(narrow(fq(p * SCALE, q)), narrow(cq(p * SCALE, q)))


ZERO = Iv(0, 0)
ONE = C(1)


def clip(a, lo, hi):
    return Iv(max(a.lo, lo), min(a.hi, hi))


def symmetric(b):
    return Iv(-b.hi, b.hi)


def increasing_ratio(x, b):
    # x/(1+b*x), increasing where its denominator is positive
    return Iv(narrow(fq(x.lo * SCALE, SCALE + b * x.lo)),
              narrow(cq(x.hi * SCALE, SCALE + b * x.hi)))


def coefficients(x, q, fixed):
    """Pi_l(t) = 1 + t B_l + t^2 C_l(t) and D_l = (Pi_l - 1)/t, l <= CUTOFF."""
    B = [ZERO] * (CUTOFF + 1)
    Cc = [ZERO] * (CUTOFF + 1)
    D = [ZERO] * (CUTOFF + 1)
    pi = [ZERO] * (CUTOFF + 1)
    pi[0] = ONE
    for l in range(1, CUTOFF + 1):
        B[l] = q * (l * (l + 1) // 2) - C(l * (l - 1) // 2)
        if fixed and l > fixed:
            Cc[l] = -(ONE + x * B[l]) / (x * x)
            D[l] = -ONE / x
            pi[l] = ZERO
            continue
        w = q * l
        h = w - C(l - 1)
        den = ONE - w * x
        num = (ONE - (l - 1) * x) * Cc[l - 1] + h * (w + B[l - 1])
        Cc[l] = num / den
        D[l] = B[l] + x * Cc[l]
        pi[l] = clip(ONE + x * D[l], 0, 2 * SCALE)
    return B, Cc, D, pi


TAIL = rational(50 * (CUTOFF + 1) ** 6, 2 ** (CUTOFF + 1))
NORM_TAIL = rational(CUTOFF + 3, 2 ** CUTOFF).hi
X_MAX = rational(1, CUTOFF).hi


def certify(box, k, r, sign):
    """Return 'signed' if nrF has the strict sign `sign` (+1 left, -1 right)
    on the box, 'empty' if the box contains no admissible parameter, and
    None if undecided.  May raise TooWide (undecided as well)."""
    z, y, delta = (Iv(lo, hi) for lo, hi in box)
    if k:
        x = rational(1, k)
    else:
        x = z * y
        if x.lo > X_MAX:
            return "empty"
        x = clip(x, 0, X_MAX)
    nx = ONE + x + z
    eta = 3 * (z + (ONE + delta) * x) / nx
    if eta.lo > SCALE or eta.hi < 0:
        return "empty"
    eta = clip(eta, 0, SCALE)
    rho = ONE - eta
    w1 = z * nx
    w3 = 3 * (ONE + (ONE + delta) * y)

    q = increasing_ratio(rho, 1)
    p = ONE - q
    aB, aC, aD, api = coefficients(x, q, k)
    bB, bC, bD, bpi = coefficients(y, q, r)
    t = [ZERO] * (CUTOFF + 1)
    mass = [ZERO] * (CUTOFF + 1)
    t[0] = mass[0] = ONE
    norm = ONE
    for s in range(1, CUTOFF + 1):
        mass[s] = mass[s - 1] * (ONE + q * (s - 1)) / s
        t[s] = mass[s] / (s + 1)
        norm = norm + mass[s]
    norm = norm + Iv(0, NORM_TAIL)
    base = -(ONE + (ONE + z) * delta) / 2

    e1 = ZERO
    avg = aC[0]
    for s in range(1, CUTOFF + 1):
        avg = (avg / (s + 1)) * s + aC[s] / (s + 1)
        e1 = e1 + mass[s] * (avg - aC[s])

    adj = ZERO
    for i in range(CUTOFF):
        w = ZERO
        d = z * aD[i]
        for j in range(1, CUTOFF - i + 1):
            w = q * w + p * t[i + j - 1] / (i + j + 1)
            adj = adj + w * (d * bB[j] + api[i] * bC[j])

    e1 = e1 + symmetric(TAIL)
    adj = adj + symmetric((ONE + z) * TAIL)
    ans = base * norm + w1 * e1 + w3 * adj
    ok = ans.lo > 0 if sign > 0 else ans.hi < 0
    return "signed" if ok else None


# ----------------------------------------------------------------- domain
AXIS_WEIGHTS = (12, 80, 1)


def cases():
    """All (k, r) cases: k = 0 means k >= CUTOFF, r = 0 means r >= CUTOFF."""
    out = [(0, 0)]
    out += [(0, r) for r in range(1, CUTOFF)]
    out += [(k, r) for k in range(1, CUTOFF) for r in range(1, (k + 4) // 2 + 1)]
    return out


def initial_box(k, r, sign):
    delta = (-2 * SCALE, -SCALE) if sign > 0 else (0, SCALE)
    zlim = rational(CUTOFF + 4, 2 * CUTOFF)
    if k:
        zz = rational(r, k)
        yy = rational(1, r)
        return ((zz.lo, zz.hi), (yy.lo, yy.hi), delta)
    if r:
        zk = rational(r, CUTOFF)
        yy = rational(1, r)
        return ((0, min(zlim.hi, zk.hi)), (yy.lo, yy.hi), delta)
    return ((0, zlim.hi), (0, X_MAX), delta)


def split(box):
    """Deterministic bisection rule: returns (lower, upper)."""
    axis = 0
    for j in (1, 2):
        if (box[j][1] - box[j][0]) * AXIS_WEIGHTS[j] > (box[axis][1] - box[axis][0]) * AXIS_WEIGHTS[axis]:
            axis = j
    lo, hi = box[axis]
    if hi - lo <= 1:
        raise RuntimeError("box cannot be split")
    mid = lo + (hi - lo) // 2
    lower = list(box)
    upper = list(box)
    lower[axis] = (lo, mid)
    upper[axis] = (mid, hi)
    return tuple(lower), tuple(upper)
