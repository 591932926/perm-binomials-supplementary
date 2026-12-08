# -*- coding: utf-8 -*-
"""Direct permutation test for the ell=3 binomial criterion (Theorem thm:ell3).

For p <= 2503, p == 1 mod 3, p not in {2,3,7}, v0 in {1,2}, 1 <= mu <= 9 with
gcd(mu, (p-1)/3) = 1 and j2 = 2(s + mu*v0^{-1}) != 0 mod 3, compare

  * the criterion: 28^s = 1 in F_p and alpha = mu*v0^{-1} != -b mod 3, where
    Sigma_p(x) = b x + c is affine and b its slope;
  * the direct permutation test of f(x) = x^{mu+v0*s} + 3 x^mu on F_p.

Run:  python verify_ell3_binomials.py
"""
from math import gcd


def primes_up_to(B):
    sieve = bytearray([1]) * (B + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(B ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:B + 1:i] = bytearray(len(sieve[i * i:B + 1:i]))
    return [i for i in range(B + 1) if sieve[i]]


def primitive_root(p):
    if p == 2:
        return 1
    fac, n = set(), p - 1
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac.add(d); n //= d
        d += 1
    if n > 1:
        fac.add(n)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fac):
            return g
    return None


def dlog3(val, zeta, p):
    """Discrete logarithm of val in mu_3 with base zeta."""
    cur, k = 1, 0
    while cur != val % p:
        cur = cur * zeta % p
        k += 1
        if k >= 3:
            return None
    return k


def criterion(p, mu, v0, s):
    g = primitive_root(p)
    zeta = pow(g, s, p)
    Sigma = []
    for x in range(3):
        t = (pow(zeta, x, p) + 3) % p
        val = pow(t, s, p)
        Sigma.append(dlog3(val, zeta, p))
    if any(u is None for u in Sigma):
        return False
    if pow(28, s, p) != 1:
        return False
    b = (Sigma[1] - Sigma[0]) % 3
    alpha = mu * pow(v0, -1, 3) % 3
    return alpha != (-b) % 3


def direct_permutes(p, mu, v0, s):
    seen = [False] * p
    for x in range(p):
        y = (pow(x, mu + v0 * s, p) + 3 * pow(x, mu, p)) % p
        if seen[y]:
            return False
        seen[y] = True
    return True


def main():
    B = 2503
    total = bad = 0
    for p in primes_up_to(B):
        if p in (2, 3, 7) or p % 3 != 1:
            continue
        s = (p - 1) // 3
        for v0 in (1, 2):
            inv = pow(v0, -1, 3)
            for mu in range(1, 10):
                if gcd(mu, s) != 1:
                    continue
                if 2 * (s + mu * inv) % 3 == 0:
                    continue
                total += 1
                pred = criterion(p, mu, v0, s)
                actual = direct_permutes(p, mu, v0, s)
                if pred != actual:
                    bad += 1
                    if bad <= 10:
                        print("MISMATCH", p, "mu=", mu, "v0=", v0,
                              "pred", pred, "actual", actual)
    print("ell=3 triples checked:", total, "mismatches:", bad)


if __name__ == "__main__":
    main()
