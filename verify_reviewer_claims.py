# -*- coding: utf-8 -*-
"""Reviewer-requested checks for JAMC-D-26-05054.

Reproduces, using the Python 3 standard library only:

  * Minor 6: orders of 3, 52, 56 modulo 61 (should be 10, 10, 15);
  * M3: equivalence of the three forms of the ell=3 necessary condition over
    primes p < 2*10^5 with p == 1 mod 3, p != 7;
  * M6: the six ell=5 zero-shift primes have Sigma_p == 0;
  * M7: which of ell = 3, 5, 7, 11 divide p^2 - 1 for the reported
    extension-field primes.

Run:  python verify_reviewer_claims.py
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


def order(a, p):
    if a % p == 0:
        return None
    k, cur = 1, a % p
    while cur != 1:
        cur = cur * a % p
        k += 1
    return k


def check_mod61():
    print("== orders modulo 61 ==")
    for a in (3, 52, 56):
        print(a, order(a, 61))


def check_ell3_equivalence():
    print("== ell=3: equivalence of the three conditions ==")
    bad = cnt = 0
    for p in primes_up_to(200000):
        if p % 3 != 1 or p == 7:
            continue
        s = (p - 1) // 3
        c28 = pow(28, s, p) == 1
        c14 = pow(2, 4 * s, p) == pow(7, s, p)
        c4 = pow(4, 2 * s, p) == pow(7, s, p)
        cnt += 1
        if not (c28 == c14 == c4):
            bad += 1
    print("primes checked:", cnt, "mismatches:", bad)


def sigma_zero(p, ell):
    s = (p - 1) // ell
    g = primitive_root(p)
    zeta = pow(g, s, p)
    if pow(1 + pow(3, ell, p), s, p) != 1:
        return None
    for x in range(ell):
        t = (pow(zeta, x, p) + 3) % p
        if pow(t, s, p) != 1:
            return False
    return True


def check_zero_shift():
    print("== M6: six ell=5 zero-shift primes ==")
    for p in (90821, 178481, 270191, 580291, 693881, 891101):
        print(p, sigma_zero(p, 5))


def check_extension_ell():
    print("== M7: ell dividing p^2 - 1 ==")
    for p in (11, 31, 59, 71, 79, 83, 97):
        divs = [ell for ell in (3, 5, 7, 11) if (p * p - 1) % ell == 0]
        print(p, "q-1 divisible by:", divs)


if __name__ == "__main__":
    check_mod61()
    check_ell3_equivalence()
    check_zero_shift()
    check_extension_ell()
