"""Reproduce the crossing coefficients in Theorem 11.6."""

import sympy as sp
from sympy.functions.combinatorial.numbers import stirling


theta = sp.symbols("theta", positive=True)
length, index, u, v = sp.symbols("l r u v", nonnegative=True)
Theta = 1 + theta


def poisson(poly):
    terms = sp.Poly(poly, length).terms()
    return sp.Poly(sum(
        coefficient * sum(stirling(degree, j, kind=2) * u**j for j in range(degree + 1))
        for (degree,), coefficient in terms
    ), u).as_expr()


def product_coefficients(shift):
    log = [
        sp.expand(sp.summation(((index + shift) / Theta)**j - index**j,
                              (index, 0, length - 1))) / j
        for j in (1, 2, 3)
    ]
    first, second, third = log
    powers = [first, second + first**2 / 2, third + first * second + first**3 / 6]
    return [sp.factor(poisson(poly)) for poly in powers]


def moment(func, joint=True):
    return sp.factor(sum(
        coefficient * sp.rf(Theta, i+j) / theta**(i+j)
        * (sp.factorial(i) * sp.factorial(j) / sp.factorial(i+j+1) if joint else 1)
        for (i, j), coefficient in sp.Poly(func, u, v).terms()
    ))


A1, A2, A3 = product_coefficients(1)
C1, C2, C3 = (p.subs(u, v) for p in product_coefficients(0))
table = [
    moment(A1)-moment(A1, False), moment(C1),
    moment(A2)-moment(A2, False), moment(A1*C1), moment(C2),
    moment(A3)-moment(A3, False), moment(A2*C1), moment(A1*C2), moment(C3),
]
for label, coeff in zip(("10", "01", "20", "11", "02", "30", "21", "12", "03"), table):
    print(label, sp.factor(coeff))

basis = (1 + 2*theta) / (3*Theta)
shift = sp.symbols("delta")
a = basis
b = 1 - basis
offset = shift + 1
m10, m01, m20, m11, m02, m30, m21, m12, m03 = table
quadratic = -m10*shift/a**2 + m01*offset/b**2 + m20/a**2 + m11/(a*b) + m02/b**2
cubic = (
    m10*shift**2/a**3 + m01*offset**2/b**3
    - 2*m20*shift/a**3 + m11*(offset/b-shift/a)/(a*b) + 2*m02*offset/b**3
    + m30/a**3 + m21/(a*a*b) + m12/(a*b*b) + m03/b**3
)
delta_0 = (2 - 17*theta)/(30*theta)
at_root = sp.factor(cubic.subs(shift, delta_0))
print("quadratic", sp.factor(quadratic))
print("cubic at root", at_root)
print("at 2/17", at_root.subs(theta, sp.Rational(2, 17)))
print("at 2/47", at_root.subs(theta, sp.Rational(2, 47)))
