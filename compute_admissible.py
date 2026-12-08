# -*- coding: utf-8 -*-
"""
Supplementary computational script for
"Permutation binomials and trinomials over finite fields via cyclotomic
mappings and difference-quotient sets" (JAMC-D-26-05054).

For an odd prime ell | p-1, s=(p-1)/ell, and coefficient 3, this script
computes the cyclotomic map Sigma_p: Z/ell Z -> Z/ell Z defined by
    (zeta^x + 3)^s = zeta^{Sigma_p(x)},
the difference-quotient set D_p, and the admissible residue set
    A_p = (Z/ell Z) \\ D_p,
exactly as in Theorem (Sigma criterion) and Proposition (diff-quotient).

Necessary-condition filter: (1 + 3^ell)^s = 1 in F_p.

Usage:
    python compute_admissible.py [B] [ell1 ell2 ...]
Default B=100000, ell=5 7 11.
Outputs per-prime data to admissible_data.csv and prints the size statistics
of Table 1 (filtered count, N_k, affine count, mean |A_p|, Pr(A_p != empty)).
"""
import sys
import csv
from math import gcd


def primes_up_to(B):
    sieve = bytearray([1]) * (B + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(B**0.5) + 1):
        if sieve[i]:
            sieve[i*i:B+1:i] = bytearray(len(sieve[i*i:B+1:i]))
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


def sigma_and_A(p, ell):
    """Return (status, Sigma, A, D) for prime field F_p.
    status: 'filtered-out' fails necessary condition; 'ok' otherwise."""
    if (p - 1) % ell != 0:
        return 'no-ell', None, None, None
    s = (p - 1) // ell
    if pow(1 + pow(3, ell, p), s, p) != 1:
        return 'filtered-out', None, None, None
    g = primitive_root(p)
    zeta = pow(g, s, p)
    Sigma = []
    for x in range(ell):
        t = (pow(zeta, x, p) + 3) % p
        val = pow(t, s, p)
        # discrete logarithm base zeta
        cur, log = 1, 0
        while cur != val:
            cur = cur * zeta % p
            log += 1
            if log >= ell:
                return 'non-root', None, None, None
        Sigma.append(log % ell)
    D = set()
    for x in range(ell):
        for y in range(ell):
            if x != y:
                num = (Sigma[y] - Sigma[x]) % ell
                den = (x - y) % ell
                D.add((num * pow(den, -1, ell)) % ell)
    A = [a for a in range(ell) if a not in D]
    return 'ok', Sigma, A, D


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    ells = [int(a) for a in sys.argv[2:]] or [5, 7, 11]
    primes = primes_up_to(B)
    rows = []
    stats = {}
    for ell in ells:
        filt = 0
        Nk = {}
        affine = 0
        sizes = []
        zero_shift = []
        for p in primes:
            if p in (2, 3):
                continue
            status, Sigma, A, D = sigma_and_A(p, ell)
            if status == 'filtered-out' or status == 'no-ell':
                continue
            if status != 'ok':
                continue
            filt += 1
            k = len(A)
            Nk[k] = Nk.get(k, 0) + 1
            sizes.append(k)
            if Sigma == [0] * ell:
                zero_shift.append(p)
            # affine iff |D|=1 iff |A|=ell-1
            if k == ell - 1:
                affine += 1
            rows.append({'ell': ell, 'p': p, 'Sigma': ' '.join(map(str, Sigma)),
                         'A': ' '.join(map(str, A)), '|A|': k})
        stats[ell] = dict(filtered=filt, Nk=Nk, affine=affine,
                          mean=sum(sizes) / len(sizes) if sizes else 0.0,
                          nonempty=sum(1 for k in sizes if k > 0),
                          zero_shift=zero_shift)

    with open('admissible_data.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['ell', 'p', 'Sigma', 'A', '|A|'])
        w.writeheader(); w.writerows(rows)

    for ell, st in stats.items():
        n = st['filtered']
        print(f"ell={ell}  filtered primes={n}")
        print(f"  N_k={st['Nk']}  affine={st['affine']}  "
              f"mean|A|={st['mean']:.3f}  Pr(A!=empty)={st['nonempty']/n:.3%}")
        print(f"  Sigma=0 primes ({len(st['zero_shift'])}): {st['zero_shift']}")


if __name__ == '__main__':
    main()
