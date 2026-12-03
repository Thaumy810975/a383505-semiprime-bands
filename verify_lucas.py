"""Compare the band residue formula with the original binomial congruence."""
from math import comb, isqrt


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def lucas(top, bottom, p):
    value = 1
    while bottom:
        top, high_digit = divmod(top, p)
        bottom, low_digit = divmod(bottom, p)
        if low_digit > high_digit:
            return 0
        value = value * comb(high_digit, low_digit) % p
    return value


def band_value(p, c, factorials):
    r, s = divmod(2 * c, p)
    x = 2 * s % p
    product = x + 2
    for j in range(1, r + 1):
        product = product * (x - j) % p
    return (-1)**r * product * pow(2 * factorials[r], -1, p) % p


def main():
    tested = 0
    for p in range(3, 150, 2):
        if not prime(p):
            continue
        factorials = [1]
        for r in range(1, p):
            factorials.append(r * factorials[-1] % p)
        for c in range(1, (p * p + 1) // 2):
            k = 2 * p * c - 1
            original = lucas(2 * p * k, k + 1, p)
            assert original == band_value(p, c, factorials), (p, c)
            if p <= 13 and c <= 3:
                assert comb(2 * p * k, k + 1) % p == original
            tested += 1
    print(f"PASS: original binomial residues agree on {tested} candidates.")


if __name__ == "__main__":
    main()
