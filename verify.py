"""Verify the Galois group and discriminant certificates using only Python."""
from fractions import Fraction
from json import loads
from math import factorial, isqrt
from pathlib import Path

BAND_LIMIT = 100


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def polynomials(limit):
    product = [2, 1]
    for r in range(1, limit + 1):
        product = [a - r * b for a, b in zip([0] + product, product + [0])]
        f = product.copy()
        f[0] += 2 * (-1)**r * factorial(r)
        yield f


def trim(coefficients):
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def remainder(f, g, p):
    f = f.copy()
    inverse = pow(g[-1], -1, p)
    while len(f) >= len(g):
        shift = len(f) - len(g)
        scale = f[-1] * inverse % p
        for j, coefficient in enumerate(g):
            f[shift + j] = (f[shift + j] - scale * coefficient) % p
        trim(f)
    return f


def gcd(f, g, p):
    while g:
        f, g = g, remainder(f, g, p)
    return f


def multiply(f, g, modulus, p):
    if not f or not g:
        return []
    product = [0] * (len(f) + len(g) - 1)
    for i, left in enumerate(f):
        for j, right in enumerate(g):
            product[i + j] += left * right
    return remainder([value % p for value in product], modulus, p)


def power(f, exponent, modulus, p):
    result = [1]
    while exponent:
        if exponent % 2:
            result = multiply(result, f, modulus, p)
        exponent //= 2
        if exponent:
            f = multiply(f, f, modulus, p)
    return result


def derivative(f, p):
    return trim([i * f[i] % p for i in range(1, len(f))])


def factor_degrees(f, p):
    f = [coefficient % p for coefficient in f]
    assert len(gcd(f, derivative(f, p), p)) == 1, (f, p)
    total = len(f) - 1
    remaining = total
    counts = [0]
    degrees = []
    frobenius = [0, 1]
    d = 1
    while 2 * d <= remaining:
        frobenius = power(frobenius, p, f, p)
        difference = frobenius + [0] * max(0, 2 - len(frobenius))
        difference[1] = (difference[1] - 1) % p
        size = len(gcd(f, trim(difference), p)) - 1
        lower = sum(j * counts[j] for j in range(1, d) if d % j == 0)
        count, residual = divmod(size - lower, d)
        assert count >= 0 and residual == 0
        counts.append(count)
        degrees.extend([d] * count)
        remaining -= d * count
        d += 1
    if remaining:
        assert remaining >= d
        degrees.append(remaining)
    assert sum(degrees) == total
    return degrees


def discriminant(f, p):
    degree = len(f) - 1
    f = [coefficient % p for coefficient in f]
    g = derivative(f, p)
    if not g:
        return 0
    value = (-1)**(degree * (degree - 1) // 2)
    while len(g) > 1:
        r = remainder(f, g, p)
        if not r:
            return 0
        m, n = len(f) - 1, len(g) - 1
        factor = pow(g[-1], m - (len(r) - 1), p)
        value = value * (-1)**(m * n) * factor % p
        f, g = g, r
    return value * pow(g[0], len(f) - 1, p) % p


def row_rank(rows):
    basis = {}
    for row in rows:
        while row:
            column = row.bit_length() - 1
            if column not in basis:
                basis[column] = row
                break
            row ^= basis[column]
    return len(basis)


def check_factorizations(fs, factor_rows):
    for r, (f, row) in enumerate(zip(fs, factor_rows, strict=True), 1):
        n = r + 1
        expected_keys = {"cycle"}
        if n >= 3:
            expected_keys.update(("point_stabilizer", "transposition"))
        assert row.keys() == expected_keys
        for label, (p, declared) in row.items():
            assert is_prime(p)
            degrees = factor_degrees(f, p)
            assert declared == degrees, (r, p, label, declared, degrees)
            if label == "cycle":
                assert degrees == [n]
            elif label == "point_stabilizer":
                assert degrees == [1, n - 1]
            else:
                assert degrees.count(2) == 1
                assert all(d == 2 or d % 2 == 1 for d in degrees)


def check_discriminants(fs, square_class_rows):
    rows = []
    for p, declared in square_class_rows:
        assert p > 2 and is_prime(p)
        row = 0
        for i, f in enumerate(fs):
            character = pow(discriminant(f, p), (p - 1) // 2, p)
            assert character in (1, p - 1), (p, i + 1)
            if character == p - 1:
                row |= 1 << i
        assert row == int(declared), p
        rows.append(row)
    assert row_rank(rows) == len(fs)


def derangement_density(limit):
    density = Fraction(1)
    proportion = Fraction(1)
    for n in range(1, limit + 2):
        proportion += Fraction((-1)**n, factorial(n))
        if n >= 2:
            density *= proportion
    return density


def main():
    cert = loads(Path(__file__).with_name("certificate.json").read_text())
    fs = list(polynomials(BAND_LIMIT))
    check_factorizations(fs, cert["factorizations"])
    print(f"PASS: factorization types for r = 1 through {BAND_LIMIT}.", flush=True)
    check_discriminants(fs, cert["square_class_rows"])
    print(f"PASS: discriminant square-class rank {BAND_LIMIT}.", flush=True)
    print(f"Prime density (approximate): {float(derangement_density(BAND_LIMIT)):.12e}.")


if __name__ == "__main__":
    main()
