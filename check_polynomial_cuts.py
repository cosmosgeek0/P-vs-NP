"""Exhaustive four-variable polynomial-and-cut comparisons from the joint manuscript review.
The pairs are enumerated deterministically. Run with Python 3.10+ and assertions on.
"""
from itertools import combinations
from math import comb
def bits(x):
    while x:
        b=x&-x
        yield b.bit_length()-1
        x^=b
def encode(subset):
    return sum(1<<(2*i) for i in bits(subset))
for d,cuts in [(2,range(1,8)),(3,[3])]:
    w=[m for m in range(16) if m.bit_count()<=d]
    index={m:1<<i for i,m in enumerate(w)}
    form={}
    groups={}
    for x in cuts:
        left=[m for m in w if m&x==m];right=[m for m in w if not m&x]
        products=set()
        for a in range(1<<len(left)):
            for b in range(1<<len(right)):
                f=0
                for i in bits(a):
                    for j in bits(b):f^=index.get(left[i]|right[j],0)
                products.add(f)
        groups[x]=products
    for i,j in combinations(range(4),2):
        v,t=1<<i,1<<j
        def term(a,b):
            r=0
            if b&(v|t)==v|t:r^=1<<(encode(a)+encode(b^v^t))
            if a&v and b&t:r^=1<<(encode(a^v)+encode(b^t))
            return r
        form[i,j]=[[term(a,b) for b in w] for a in w]
    keep={h:sum(1<<n for n in range(256) if sum((n>>(2*i))&3 for i in range(4))<=d+h-2) for h in range(d+1)}
    D={p:[0]*(1<<len(w)) for p in form}
    for f in range(1,1<<len(w)):
        k,*rest=bits(f);g=f^(1<<k);h=min([w[k].bit_count()]+[w[l].bit_count() for l in rest])
        edges=[]
        for p,M in form.items():
            t=D[p][g]^M[k][k]
            for l in rest:t^=M[k][l]^M[l][k]
            D[p][f]=t
            if t&keep[h]:edges.append(p)
        for x,prod in groups.items():
            assert (f in prod)==all(((x>>i)^(x>>j))%2==0 for i,j in edges),(d,f,x)
    print(d,len(groups)*((1<<len(w))-1))
n=sum(comb(2925,i) for i in range(5))*(2925-1417)
assert n==4596180601413908
print(n)
