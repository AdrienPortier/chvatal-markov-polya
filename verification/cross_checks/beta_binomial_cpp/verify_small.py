#!/usr/bin/env python3
"""Exact finite certificate for the weak-reinforcement localization theorem."""

from argparse import ArgumentParser
from math import comb

try:
    from gmpy2 import mpz as integer
except ImportError:
    integer = int

ZERO = integer(0)
ONE = integer(1)
N_MAX = 182


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def multiply_linear(coefficients, constant, slope):
    product = [coefficient * constant for coefficient in coefficients] + [ZERO]
    for index, coefficient in enumerate(coefficients, 1):
        product[index] += coefficient * slope
    return product


def divide_linear(coefficients, constant, slope):
    """Divide exactly in Z[rho] by a known factor of positive slope."""
    require(slope > 0, "linear divisor must have positive slope")
    quotient = [ZERO] * (len(coefficients) - 1)
    quotient[-1], remainder = divmod(coefficients[-1], slope)
    require(not remainder, "non-integral leading quotient")
    for index in range(len(quotient) - 1, 0, -1):
        entry = coefficients[index] - constant * quotient[index]
        quotient[index - 1], remainder = divmod(entry, slope)
        require(not remainder, "non-integral quotient")
    require(constant * quotient[0] == coefficients[0], "nonzero remainder")
    return quotient


def tail_numerator(n, k):
    """Numerator of P(X_k>k), over prod_i (n+i*rho)."""
    term = [integer(k)]
    for index in range(1, n):
        term = multiply_linear(term, k, index)
    answer = term[:]
    for y in range(1, n - k):
        term = divide_linear(term, k, n - y)
        term = multiply_linear(term, n - k, y - 1)
        weight = comb(n, y)
        for index, coefficient in enumerate(term):
            answer[index] += weight * coefficient
    return answer


def interval_transform(coefficients, a, b, n):
    """Return n^d (1+t)^d P((a+b*t)/(n*(1+t))) via Horner's rule."""
    transformed = [coefficients[-1]]
    denominator_power = [ONE]
    for coefficient in reversed(coefficients[:-1]):
        denominator_power = multiply_linear(denominator_power, n, n)
        transformed = multiply_linear(transformed, a, b)
        transformed = [
            u + coefficient * v for u, v in zip(transformed, denominator_power)
        ]
    return transformed


def check_interval(coefficients, a, b, n, k, sign):
    if a >= b:
        return 0
    transformed = interval_transform(coefficients, a, b, n)
    signed = [sign * coefficient for coefficient in transformed]
    require(
        min(signed) >= 0
        and any(signed)
        and (a == 0 or signed[0] > 0)
        and (b == n or signed[-1] > 0),
        f"certificate failed for n={n}, k={k}, interval=[{a}/{n}, {b}/{n}], sign={sign}",
    )
    return 1


def verify(n_min, n_max):
    left = right = 0
    for n in range(n_min, n_max + 1):
        first = max(1, 2 * n // 3 - 1)
        previous = tail_numerator(n, first)
        for k in range(first, n - 1):
            following = tail_numerator(n, k + 1)
            difference = [a - b for a, b in zip(previous, following)]
            previous = following
            while difference and not difference[-1]:
                difference.pop()
            require(difference, f"zero difference polynomial for n={n}, k={k}")
            # These half intervals contain the two critical comparisons.
            a = max(0, 3 * (k + 1) - 2 * n)
            b = min(n, 3 * k - 2 * n)
            left += check_interval(difference, a, n, n, k, -1)
            right += check_interval(difference, 0, b, n, k, 1)
    return left, right


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--from-n", type=int, default=3)
    parser.add_argument("--to-n", type=int, default=N_MAX)
    options = parser.parse_args()
    if not 3 <= options.from_n <= options.to_n <= N_MAX:
        parser.error(f"require 3 <= --from-n <= --to-n <= {N_MAX}")
    left, right = verify(options.from_n, options.to_n)
    print(f"Small samples {options.from_n}..{options.to_n}: left={left}, right={right}")


if __name__ == "__main__":
    main()

