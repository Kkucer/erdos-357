"""Rigorous upper Riemann sum for (U7); all comparisons are integer ones."""
from math import factorial


def exp_lower(a, b):
    # Nonnegative rational input, degree 12 Taylor minorant.
    assert a >= 0 and b > 0
    denominator = factorial(12) * b**12
    value = 1
    for k in range(12, 0, -1):
        value = a * value + (factorial(12)//factorial(k-1)) * b**(13-k)
    return value, denominator


def passes(i, j):
    # lambda = 3/20, x = i/1000, price = j/10000.
    num, den = exp_lower(j, 10000)
    for k in (2, 3):
        rhs, unit = exp_lower(150*(2*k-1), i)
        if sum(den**h * num**(k-h) for h in range(1, k+1))*unit > rhs*num**k:
            return False
    return True


if __name__ == '__main__':
    total = 1500000
    j = 0
    for i in range(1, 1001):
        while not passes(i, j):
            j += 1
        total += j
    assert total < 1850000
    print('PRICE_OK', total, '/', 10**7, 'max_price', j, '/', 10000)
