"""Check the 32-point counterexample to Fancsali–Sziklai–Takáts, Conjecture 20.
Run with python3 witness.py. No packages or data files are needed.
Both field elements and polynomials over F2 use one bit per coefficient.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd
if not __debug__:
    raise SystemExit("Use Python without -O.")

def remainder(f,g):
    while f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length()-g.bit_length())
    return f

def mul(a,b):
    z=0
    while b:
        if b&1:
            z ^= a
        b >>= 1
        a <<= 1
    return remainder(z,0b10000011)    # x^7 + x + 1

F=range(128)
# Multiplication by every nonzero residue permutes the 128 residues.
inverse={}
for a in F[1:]:
    row=[mul(a,b) for b in F]
    assert len(set(row))==128
    inverse[a]=row.index(1)

def P(x):
    x2=mul(x,x)
    x4=mul(x2,x2)
    x8=mul(x4,x4)
    return mul(x8,x8)^x8^x4^x

def slope(A,B):
    x,y=A
    u,v=B
    return None if u==x else mul(v^y,inverse[u^x])

T={t for t in F if not P(t)}
U=set(product((0,1),T))
D={slope(A,B) for A,B in combinations(U,2)}
assert len(T)==16 and len(U)==32 and D==T|{None}
print("U = {0,1} times",sorted(T))
outside=0
for A in product(F,repeat=2):
    if A not in U:
        assert any(slope(A,B) not in D for B in U)
        outside+=1
assert outside==16352
print("All 496 pairs checked. Each of the",outside,"outside points adds a direction.")

# For finite slopes the projection polynomial is P(X)^2. At infinity it is
# (X^2+X)^16. Verify the projection multiset in both cases, then divide.
counts=Counter()
for d in D:
    image=Counter(x if d is None else y^mul(x,d) for x,y in U)
    if d is None:
        assert image==Counter({0:16,1:16})
        R=(1<<32)^(1<<16)
    else:
        assert image==Counter({t:2 for t in T})
        R=(1<<32)^(1<<16)^(1<<8)^(1<<2)
    H=remainder((1<<128)^2,R)^2      # H = RQ - X^128 in characteristic 2
    exponents=[j for j in range(1,129) if (H>>j)&1]
    s=gcd(*image.values())
    t=gcd(*(j&-j for j in exponents))
    assert (s,t)==((16,16) if d is None else (2,4))
    counts[s,t]+=1
    if d==0:
        print("Horizontal H has exponents",exponents,"and s,t =",s,t)
assert counts==Counter({(2,4):16,(16,16):1})
print("PASS. Direction counts by (s,t):",dict(counts))
