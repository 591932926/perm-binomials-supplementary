# -*- coding: utf-8 -*-
"""Direct permutation test for the trinomial criterion (Theorem thm:trinomial).

For F_p with p == 1 mod 3, s = (p-1)/3, the trinomial
    F_mu(x) = x^{mu+2s} + c x^{mu+s} + x^mu
is predicted to permute F_p iff
    gcd(mu, s) = 1,  ((c+2)/(c-1))^s = 1  and  mu+s != 0 mod 3.

The sample below uses p < 400, c in {2,3,4,5,-1,-3}, 1 <= mu <= 12, and
compares the criterion with element-by-element evaluation on F_p.

Run:  python verify_trinomials.py
"""
from math import gcd


def direct_permutes(p, c, mu, s):
    seen = [False] * p
    for x in range(p):
        y = (pow(x, mu + 2 * s, p) + c * pow(x, mu + s, p) + pow(x, mu, p)) % p
        if seen[y]:
            return False
        seen[y] = True
    return True


def main():
    total = bad = 0
    for p in range(7, 400):
        if any(p % d == 0 for d in range(2, int(p ** 0.5) + 1)):
            continue
        if p % 3 != 1:
            continue
        s = (p - 1) // 3
        for c in (2, 3, 4, 5, -1, -3):
            if c % p in (1, -2) or p in (2, 5):
                continue
            ratio = ((c + 2) * pow(c - 1, p - 2, p)) % p
            cond_ratio = pow(ratio, s, p) == 1
            for mu in range(1, 13):
                if gcd(mu, s) != 1:
                    continue
                cond_mu = (mu + s) % 3 != 0
                pred = cond_ratio and cond_mu
                actual = direct_permutes(p, c % p, mu, s)
                total += 1
                if pred != actual:
                    bad += 1
                    if bad <= 10:
                        print("MISMATCH", p, "c=", c, "mu=", mu,
                              "pred", pred, "actual", actual)
    print("trinomial cases checked:", total, "mismatches:", bad)


if __name__ == "__main__":
    main()
