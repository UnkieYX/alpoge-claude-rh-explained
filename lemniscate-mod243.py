"""Finite coefficient calculation in the last section of lemniscate-excess.tex."""

from fractions import Fraction
from functools import cache
from math import comb, factorial, prod

modulus = 243


@cache
def coefficient(j, degree):
    """Coefficient after removing w**degree from E(y)**j."""
    if j == 0:
        return Fraction(degree == 0)
    return sum(
        Fraction(comb(2*i, i), 4**i * (4*i+1)) * coefficient(j-1, degree-i)
        for i in range(1, degree+1) if i != 2
    )


def reduce_fraction(value):
    # Every supplied rational is 3-integral by the denominator bounds.
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def multiply(left, right):
    """Multiply ascending coefficient lists in (Z/243Z)[z]."""
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] = (result[i+j] + a*b) % modulus
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def reciprocal(a, b):
    """Five geometric-series terms invert the linear unit a+b*z."""
    assert b % 3 == 0
    inverse = pow(a, -1, modulus)
    return [inverse * pow(-b*inverse, i, modulus) % modulus for i in range(5)]


def term(j, r):
    weight = coefficient(j, 2*r) * (-24)**r  # w**(2*r) * q**r
    if r <= j:
        result = [reduce_fraction(weight * Fraction(9*(-1)**j, factorial(j)))]
        for i in range(r):
            result = multiply(result, [-i, 1])
        for i in range(1, j-r+1):
            result = multiply(result, [i, 9])
        return result

    d = r-j-1
    k = d//9
    divisors = [(i, 3 if i % 3 == 0 else 1) for i in range(1, d+1) if i % 9]
    denominator = factorial(j) * 9**k * prod(scale for _, scale in divisors)
    result = [reduce_fraction(weight * Fraction((-1)**j, denominator))]
    for i in range(k+1, r):
        result = multiply(result, [-i, 1])
    for i, scale in divisors:
        result = multiply(result, reciprocal(-(i//scale), 9//scale))
    return result


polynomial = [9]
for j in range(1, 20):
    for r in range(1, 20):
        summand = term(j, r)
        polynomial.extend([0] * (len(summand) - len(polynomial)))
        for i, value in enumerate(summand):
            polynomial[i] = (polynomial[i] + value) % modulus
while polynomial[-1] == 0:
    polynomial.pop()
assert polynomial == [0, 225, 0, 81, 81]
print("Polynomial coefficients modulo 243, in ascending order:", polynomial)
