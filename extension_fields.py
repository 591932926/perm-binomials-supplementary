# -*- coding: utf-8 -*-
"""
Extension-field verification for the supplementary material.

For q = p^e and ell | q-1, implements F_{p^2} = F_p[t]/(t^2 - nr) with nr a
non-residue, finds a primitive element, builds the discrete-log table, and
computes Sigma_q, D_q and A_q exactly as in Proposition (extension law).

Lists, for the sampled squares q=p^2, the ell dividing q-1, the necessary-filter
outcome, Sigma_q and A_q. Run:  python extension_fields.py
"""
from math import gcd


def setup(p):
    nr = 2
    for c in range(2, p):
        if pow(c, (p - 1)//2, p) == p - 1:
            nr = c; break

    def mul(u, v):
        a, b = u; c, d = v
        return ((a*c + b*d*nr) % p, (a*d + b*c) % p)

    def pw(u, e):
        r = (1, 0); base = u
        while e:
            if e & 1: r = mul(r, base)
            base = mul(base, base); e >>= 1
        return r

    n = p*p - 1; fac = set(); d = 2
    while d*d <= n:
        while n % d == 0: fac.add(d); n //= d
        d += 1
    if n > 1: fac.add(n)
    h = None
    for a in range(p):
        for b in range(p):
            if a == 0 and b == 0: continue
            cand = (a, b)
            if pw(cand, p*p - 1) != (1, 0): continue
            if all(pw(cand, (p*p - 1)//q) != (1, 0) for q in fac):
                h = cand; break
        if h: break
    log = {(1, 0): 0}; cur = (1, 0)
    for k in range(1, p*p - 1):
        cur = mul(cur, h); log[cur] = k
    return mul, pw, log


def analyze(p, ell):
    q = p*p
    if (q - 1) % ell != 0:
        return "ell does not divide q-1"
    s = (q - 1)//ell
    mul, pw, log = setup(p)
    if pw((1 + pow(3, ell, p), 0), s) != (1, 0):
        return "filtered out"
    inv = {v: k for k, v in log.items()}
    h = inv[1]
    zeta = pw(h, s)
    zx = [(1, 0)]
    for _ in range(1, ell):
        zx.append(mul(zx[-1], zeta))
    Sigma = []
    for x in range(ell):
        t = ((zx[x][0] + 3) % p, zx[x][1])
        val = pw(t, s)
        if val not in log:
            return "zero/non-root"
        Sigma.append(log[val] % ell)
    D = set()
    for x in range(ell):
        for y in range(ell):
            if x != y:
                D.add(((Sigma[y] - Sigma[x]) * pow(x - y, -1, ell)) % ell)
    A = [a for a in range(ell) if a not in D]
    return f"Sigma={Sigma} A={A}"


if __name__ == '__main__':
    for p in (11, 31, 59, 71, 79, 83, 97):
        print(f"p={p}  q={p*p}")
        for ell in (3, 5, 7):
            print(f"   ell={ell}: {analyze(p, ell)}")
