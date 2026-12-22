"""Verify exact liar-count formulas against brute force."""
from math import gcd
from sympy import factorint, isprime

def odd_part(m):
    s = 0
    while m % 2 == 0:
        m //= 2; s += 1
    return s, m

def fermat_liars_formula(n, fac):
    """#{a in [1,n-1] : a^(n-1) = 1 mod n}  =  prod gcd(n-1, p-1)."""
    r = 1
    for p in fac:
        r *= gcd(n - 1, p - 1)
    return r

def strong_liars_formula(n, fac):
    """Monier (1980)."""
    s, d = odd_part(n - 1)
    w = len(fac)
    nu = min(odd_part(p - 1)[0] for p in fac)
    prod = 1
    for p in fac:
        _, dp = odd_part(p - 1)
        prod *= gcd(d, dp)
    return (1 + (2 ** (w * nu) - 1) // (2 ** w - 1)) * prod

def brute(n):
    s, d = odd_part(n - 1)
    f = m = 0
    for a in range(1, n):
        if pow(a, n - 1, n) == 1:
            f += 1
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            m += 1; continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                m += 1; break
    return f, m

bad = 0; checked = 0
for n in range(9, 20001, 2):
    if isprime(n):
        continue
    fac = factorint(n)
    # Monier's formula assumes squarefree-independent structure; check all n
    bf, bm = brute(n)
    ff = fermat_liars_formula(n, fac)
    fm = strong_liars_formula(n, fac)
    checked += 1
    if bf != ff or bm != fm:
        bad += 1
        if bad <= 15:
            sq = "squarefree" if all(e == 1 for e in fac.values()) else "NOT squarefree"
            print(f"MISMATCH n={n} {dict(fac)} {sq}: fermat bf={bf} f={ff} | strong bf={bm} f={fm}")
print(f"\nchecked {checked} odd composites < 20000, mismatches: {bad}")
