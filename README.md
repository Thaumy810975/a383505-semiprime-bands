# Semiprime lower bounds in OEIS A383505

## Problem Statement

For a positive integer $n$, write $a(n)$ for the least integer $k\ge0$ with $\binom{nk}{k+1}\equiv-1\pmod n$, or $-1$ if there is no solution. We study $n=2p$ for odd primes $p$. [OEIS A383505](https://oeis.org/A383505)

## Main Result

There is a set of primes of positive relative natural density on which every solution for $n=2p$ has $k\ge101p^2-1$. For the specific prime family constructed here, the relative density among primes is exactly

$$
\prod_{d=2}^{101}\left(\sum_{j=0}^{d}\frac{(-1)^j}{j!}\right)
\approx4.656562131901\times10^{-44}.
$$

The result is a lower bound for any solution in the family. The existence of solutions for the general modulus $2p$ remains open in this work.

[English paper (PDF)](proof.pdf) · [LaTeX source](proof.tex) · [中文证明](中文证明.md) · [Finite-field certificate](certificate.json)

## How to Verify

Use Python 3.10 or newer for the two standard-library checks.

```sh
python3 verify.py
python3 verify_lucas.py
```

The first checks all 298 listed factorization certificates and the discriminant square-class rank of 100. It also prints the numerical density. The second compares the interval identity with the original binomial coefficient modulo $p$ on 108,124 candidates.

An independent check uses the pinned FLINT package.

```sh
uv run --with-requirements requirements.txt python3 verify_independent.py
```

Run `tectonic proof.tex` to rebuild the PDF. In the certificate, row $r$ of `factorizations` is indexed by $r=1,\ldots,100$. Each pair lists a prime and sorted factor degrees. In `square_class_rows`, bit $r-1$ of the decimal mask is 1 exactly when the $r$-th discriminant is a nonsquare modulo the listed prime.

## Proof / Construction Overview

Write $k=2pc-1$ and split $2c$ into quotient and remainder modulo $p$. Lucas's theorem expresses the residue on each interval as a fixed polynomial in the remainder. Factorization patterns imply that each of the first 100 relevant polynomials has full symmetric Galois group. Their independently verified discriminant square classes give the full direct product. Chebotarev's theorem then counts primes for which all 100 Frobenius permutations have no fixed point.

## AI Assistance Disclosure

Zhang Weizhi directed the investigation. OpenAI Codex derived the argument, wrote and ran the verification code, and drafted the materials. The proof, certificate and code are provided for independent review. No independent human review has been recorded.

## License

Code is available under the [MIT License](LICENSE). The paper and documentation are available under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).
