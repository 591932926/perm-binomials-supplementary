"""Kummer rank and splitting-field degree for the zero-shift primes.

For an odd prime ell let N be the splitting field over Q of
    H_ell(X) = (X^ell - 3)^ell - 1.
Its roots alpha satisfy alpha^ell = 3 + zeta_ell^x.  With K = Q(zeta_ell),
Kummer theory gives
    [N:Q] = (ell - 1) * ell^r,
where r is the rank of the classes of 3 + zeta_ell^x (x in Z/ell Z) in
K^*/K*^ell.  This script factors those elements in Z[zeta_ell] with PARI/GP,
builds the prime-ideal exponent matrix modulo ell, and computes its rank r.

Dependency: a PARI/GP executable (gp).  Its location is taken from the
environment variable PARIGP, or else `gp` on PATH, or C:\\Pari64\\gp.exe.

Run:  python kummer_splitting_field.py
"""

import ast
import os
import shutil
import subprocess

PRIMES_BELOW_1E6 = 78498  # pi(10^6)

ELLS = (3, 5, 7, 11)


def gp_executable():
    env = os.environ.get("PARIGP")
    if env and os.path.exists(env):
        return env
    found = shutil.which("gp")
    if found:
        return found
    fallback = r"C:\Pari64\gp.exe"
    if os.path.exists(fallback):
        return fallback
    raise RuntimeError("PARI/GP executable `gp` not found; set PARIGP.")


def gp_exponent_rows(gp, ell):
    """Return list of (i, prime, generator_tuple, exponent) from PARI."""
    code = (
        f"ell={ell}; nf=nfinit(polcyclo(ell));"
        "for(i=0,ell-1,"
        "a=if(i==0,4,3+x^i); f=idealfactor(nf,a); nr=matsize(f)[1];"
        "for(j=1,nr, id=f[j,1];"
        'print(i,";",id[1],";",Vec(id[2]),";",f[j,2]))); quit;'
    )
    out = subprocess.run(
        [gp, "-q", "-f"],
        input=code, capture_output=True, text=True, check=True,
    ).stdout
    rows = []
    for line in out.splitlines():
        line = line.strip()
        if not line:
            continue
        i, p, gen, exp = line.split(";")
        rows.append((int(i), int(p), tuple(ast.literal_eval(gen)), int(exp)))
    return rows


def mod_rank(matrix, p):
    """Gaussian elimination rank of a matrix over F_p."""
    a = [row[:] for row in matrix]
    if not a:
        return 0
    m = len(a[0])
    rank = 0
    for c in range(m):
        piv = next((i for i in range(rank, len(a)) if a[i][c] % p != 0), None)
        if piv is None:
            continue
        a[rank], a[piv] = a[piv], a[rank]
        inv = pow(a[rank][c] % p, p - 2, p)
        a[rank] = [(v * inv) % p for v in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][c] % p != 0:
                f = a[i][c] % p
                a[i] = [(a[i][j] - f * a[rank][j]) % p for j in range(m)]
        rank += 1
        if rank == len(a):
            break
    return rank


def main():
    gp = gp_executable()
    for ell in ELLS:
        rows = gp_exponent_rows(gp, ell)
        ideals, col = [], {}
        mat = [[0] * 0 for _ in range(ell)]
        for i, p, gen, exp in rows:
            key = (p, gen)
            if key not in col:
                col[key] = len(ideals)
                ideals.append(key)
        mat = [[0] * len(ideals) for _ in range(ell)]
        for i, p, gen, exp in rows:
            mat[i][col[(p, gen)]] = exp % ell
        r = mod_rank(mat, ell)
        degree = (ell - 1) * ell ** r
        expected = PRIMES_BELOW_1E6 / degree
        print(f"ell={ell:2d}  r={r}  [N:Q]={degree}  "
              f"density=1/{degree}  expected split primes below 10^6 ~ {expected:.4g}")


if __name__ == "__main__":
    main()
