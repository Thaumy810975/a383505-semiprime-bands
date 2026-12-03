"""Recompute the finite-field certificate with FLINT."""
from json import loads
from math import factorial, isqrt
from pathlib import Path

from flint import nmod_poly


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def polynomial(r, p):
    x = nmod_poly([0, 1], p)
    f = x + 2
    for j in range(1, r + 1):
        f *= x - j
    return f + 2 * (-1)**r * factorial(r) % p


def rank(rows, columns):
    for col in range(columns):
        pivotal = next(row for row in rows[col:] if row[col])
        rows.remove(pivotal)
        rows.insert(col, pivotal)
        for row in rows[col + 1:]:
            if row[col]:
                row[:] = [x ^ y for x, y in zip(row, pivotal)]
    return columns


def main():
    cert = loads(Path(__file__).with_name("certificate.json").read_text())
    patterns = cert["factorizations"]
    assert len(patterns) == 100
    for r, row in enumerate(patterns, 1):
        for p, expected in row.values():
            assert prime(p)
            f = polynomial(r, p)
            _, factors = f.factor()
            assert all(multiplicity == 1 for _, multiplicity in factors)
            assert sorted(factor.degree() for factor, _ in factors) == expected
    matrix = []
    for p, mask in cert["square_class_rows"]:
        assert p > 2 and prime(p)
        residues = {i * i % p for i in range(1, p)}
        row = []
        for r in range(1, len(patterns) + 1):
            f = polynomial(r, p)
            discr = int(f.resultant(f.derivative())) * (-1)**(r * (r + 1) // 2)
            residue = discr % p
            assert residue != 0
            row.append(int(residue not in residues))
        assert int(mask) == sum(bit << i for i, bit in enumerate(row))
        matrix.append(row)
    assert len(matrix) >= len(patterns)
    assert rank(matrix, len(patterns)) == len(patterns)
    print("PASS: FLINT independently verified the factorization and square-class certificates.")


if __name__ == "__main__":
    main()
