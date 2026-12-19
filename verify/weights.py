"""Enumerate every binary subspace in four small ambient spaces.
Compute projective support, each minimum point weight, dimensions and scalar
fields separately. Compare the observed dimensions with the interval in §7.1.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from functools import lru_cache
if not __debug__:
    raise SystemExit("Assertions required.")

def subspaces(n):
    for k in range(n+1):
        for piv in combinations(range(n),k):
            pos=[(i,j) for i,r in enumerate(piv) for j in range(r+1,n) if j not in piv]
            rows=[1<<j for j in piv]
            for u in range(1<<len(pos)):
                # Gray-code update of the entries in the row-reduced basis
                if u:
                    i,j=pos[(u&-u).bit_length()-1]
                    rows[i]^=1<<j
                yield tuple(rows)

@lru_cache(None)
def gaussian(n,j):
    if j==0 or n==j:
        return 1
    return gaussian(n-1,j)+(1<<(n-j))*gaussian(n-1,j-1)

def check(h,v):
    q=1<<h
    mod={2:0b111,3:0b1011,4:0b10011}[h]
    def times(x,u):
        z=0
        while x:
            if x&1:z^=u
            u<<=1
            if u&q:u^=mod
            x>>=1
        return z
    size=q**v
    scale=[[sum(times(x,(z>>(j*h))&(q-1))<<(j*h) for j in range(v))
            for z in range(size)] for x in range(q)]
    direction=[0]*size
    cnt=0
    for z in range(1,size):
        if direction[z]:
            continue
        cnt+=1
        for x in range(1,q):
            w=scale[x][z]
            assert not direction[w]
            direction[w]=cnt
    assert cnt==(size-1)//(q-1)
    # A field of degree j consists of the solutions x^(2^j)=x.
    generators={}
    for j in range(2,h+1):
        if h%j:continue
        for x in range(2,q):
            y=x
            for l in range(1,h+1):
                y=times(y,y)
                if y==x:break
            if l==j:
                generators[j]=x
                break
        assert j in generators
    collection=defaultdict(set)
    allranks=Counter()
    noncol=0
    for rows in subspaces(h*v):
        m=len(rows)
        allranks[m]+=1
        if m<2:continue
        U=[0]
        for z in rows:
            U.extend([w^z for w in U])
        weight=Counter(map(direction.__getitem__,U[1:]))
        if len(weight)<2:continue
        noncol+=1
        a=(min(weight.values())+1).bit_length()-1
        assert all((value&(value+1))==0 for value in weight.values())
        M=(len(weight)-1).bit_length()-1
        assert m-a==M and len(weight)>=3
        represented=tuple(sorted(weight))
        deg=max([1]+[j for j,x in generators.items() if all(scale[x][z] in U for z in rows)])
        collection[represented].add((m,a,deg))
    assert [allranks[k] for k in range(h*v+1)]==[gaussian(h*v,k) for k in range(h*v+1)]
    distribution=Counter()
    for D,tr in collection.items():
        d=max(z for _,_,z in tr)
        M=(len(D)-1).bit_length()-1
        assert gcd(h,M)%d==0
        assert {m for m,a,z in tr}==set(range(M+1,M+d+1))
        assert all(m<M+d or a==d==z for m,a,z in tr)
        distribution[d]+=1
    print(f"GF({q})^{v} binary spaces {sum(allranks.values())}, noncollinear {noncol}, direction sets {len(collection)}, by d_max {dict(sorted(distribution.items()))}")
    return sum(allranks.values()),noncol,len(collection)

if __name__=='__main__':
    results=[check(*w) for w in [(2,2),(2,3),(3,2),(4,2)]]
    print('Totals',*(sum(x) for x in zip(*results)))
    print('PASS')
