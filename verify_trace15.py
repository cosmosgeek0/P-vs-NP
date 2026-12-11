#!/usr/bin/env python3
"""Independent exact checks for the paper. Python stdlib only.
All field elements are in the specified polynomial basis (not a normal basis).
For n=7..10 enumerate EVERY binary 2-plane exactly once by RREF.
"""
import itertools, json, math
from collections import Counter

MODULI={7:0x83,8:0x11b,9:0x203,10:0x409}
SOURCE_TOP={7:0x76e42cc7f, 8:0x304604b7c39455565f,
            9:0x3ab8c3ded6e454b6479bea9ffb434357,
            10:0x2100f0cd8e545d6983b555c53de7e76b59a5c793b53a78cba628a}
SOURCE_MIN_PAIR={7:(1,2),8:(1,188),9:(1,26),10:(1,14)}

def poly_mod(x,mod):
    while x and x.bit_length()>=mod.bit_length():
        x ^= mod<<(x.bit_length()-mod.bit_length())
    return x

def check_irreducible(mod,n):
    assert mod.bit_length()==n+1 and mod&1
    for deg in range(1,n//2+1):
        for div in range((1<<deg)|1,1<<(deg+1),2):
            if poly_mod(mod,div)==0:return False
    return True

class GF:
    def __init__(self,n,mod): self.n=n;self.mod=mod;self.mask=(1<<n)-1
    def mul(self,a,b):
        ans=0
        while b:
            if b&1:ans ^= a
            a <<=1
            if a&(1<<self.n):a^=self.mod
            b>>=1
        return ans & self.mask
    def sq(self,a):return self.mul(a,a)
    def pow2(self,a,k):
        for _ in range(k%self.n):a=self.sq(a)
        return a
    def trace(self,x):
        a=x;t=x
        for _ in range(1,self.n):a=self.sq(a);t^=a
        assert t in (0,1), (self.n,x,t)
        return t
    def pow15(self,x):
        a=x;b=self.sq(x);c=self.sq(b);d=self.sq(c)
        return self.mul(self.mul(self.mul(a,b),c),d)

def polar_from_values(k,vs):
    acc=0
    for bits in range(16):
        x=0
        for i in range(4):
            if bits>>i&1:x^=vs[i]
        acc ^= k.trace(k.pow15(x))
    return acc

def moore4(k,vs):
    mat=[[k.pow2(v,j) for v in vs] for j in range(4)]
    total=0
    for perm in itertools.permutations(range(4)):
        a=1
        for i,j in enumerate(perm):a=k.mul(a,mat[i][j])
        total ^= a
    return k.trace(total)

def anf_of_trace(k):
    n=k.n;f=[k.trace(k.pow15(x)) for x in range(1<<n)];a=f[:]
    for j in range(n):
        for s in range(1<<n):
            if (s>>j)&1:a[s]^=a[s^(1<<j)]
    assert not any(v for s,v in enumerate(a) if s.bit_count()>4)
    for s,v in enumerate(a):
        if s.bit_count()==4:
            vs=[1<<j for j in range(n) if (s>>j)&1]
            assert moore4(k,vs)==v
    return a

def flatten_rows(a,n):
    pairs=list(itertools.combinations(range(n),2));idx={p:i for i,p in enumerate(pairs)}
    rows=[0]*len(pairs)
    for quartet in itertools.combinations(range(n),4):
        s=sum(1<<j for j in quartet)
        if a[s]:
            w,x,y,z=quartet
            for p,q in [((w,x),(y,z)),((w,y),(x,z)),((w,z),(x,y))]:
                i=idx[p];j=idx[q]
                rows[i]^=1<<j;rows[j]^=1<<i
    return pairs,rows

def gf2_rank(rows):
    piv={}
    for v in rows:
        while v:
            j=v.bit_length()-1
            if j not in piv:piv[j]=v;break
            v ^= piv[j]
    return len(piv)

def plane_rref(n):
    for i in range(n-1):
        for j in range(i+1,n):
            a_free=[k for k in range(i+1,n) if k!=j]
            b_free=list(range(j+1,n))
            aa=[(1<<i)|sum(((m>>r)&1)<<p for r,p in enumerate(a_free)) for m in range(1<<len(a_free))]
            bb=[(1<<j)|sum(((m>>r)&1)<<p for r,p in enumerate(b_free)) for m in range(1<<len(b_free))]
            for a in aa:
                for b in bb:yield a,b

def twoform_rank(a,b,n,pairs,rows):
    w=0
    for p,(i,j) in enumerate(pairs):
        if (((a>>i)&1)&((b>>j)&1))^(((a>>j)&1)&((b>>i)&1)):w ^=rows[p]
    r=[0]*n
    for t,(i,j) in enumerate(pairs):
        if (w>>t)&1:r[i] ^= 1<<j;r[j]^=1<<i
    return gf2_rank(r)

def lin(k,a,b,c):
    mul=k.mul;p2=k.pow2
    s=mul(mul(a,b),a^b)
    r=mul(a,p2(b,2))^mul(p2(a,2),b)
    r8=mul(a,p2(b,3))^mul(p2(a,3),b)
    be1=p2(s,2)^p2(r8,-1)^p2(s,-2)
    be2=p2(r,1)^p2(r,-1)
    be3=p2(s,1)
    bs=[be1,be2,be3];L=0
    for j,coef in enumerate(bs,1):
        L ^=mul(coef,p2(c,j)) ^p2(mul(coef,c),-j)
    P=(mul(be3,c) ^mul(p2(be2,1),p2(c,1))^mul(p2(be1,2),p2(c,2))
       ^mul(p2(be1,3),p2(c,4))^mul(p2(be2,3),p2(c,5))^mul(p2(be3,3),p2(c,6)))
    assert p2(L,3)==P,(k.n,a,b,c,bs,L,P)
    return L

def binary_contraction_field_test(k,anf):
    # Exact nonbinary decomposable kernel witness for n=9, as recorded in source.
    if k.n!=9:return None
    u=[1,256,128,64,32,16,8,4,2]
    v=[1,170,136,160,128,510,408,480,384]
    pairs,rows=flatten_rows(anf,9)
    t=[k.mul(u[i],v[j])^k.mul(u[j],v[i]) for (i,j) in pairs]
    assert any(t)
    pos={pair:i for i,pair in enumerate(pairs)}
    for i,j,ell,m in itertools.combinations(range(9),4):
        pl = k.mul(t[pos[(i,j)]],t[pos[(ell,m)]])
        pl ^= k.mul(t[pos[(i,ell)]],t[pos[(j,m)]])
        pl ^= k.mul(t[pos[(i,m)]],t[pos[(j,ell)]])
        assert pl==0, (i,j,ell,m,pl)
    for q in range(len(pairs)):
        total=0
        for p in range(len(pairs)):
            if (rows[p]>>q)&1:total ^=t[p]
        assert total==0
    # canonical Moore row duality z_i(u)=delta_{i0}, z_i(v)=delta_{i4}
    for i in range(9):
        for vec, pos in [(u,0),(v,4)]:
            dot=0
            for j,vj in enumerate(vec):dot ^=k.mul(k.pow2(1<<j,i),vj)
            assert dot==int(i==pos),(i,dot,pos)
    cubic=k.mul(k.mul(t[0],t[1]),t[0]^t[1])
    assert cubic!=0
    return {'nonbinary_plucker_cubic':cubic,'kernel_witness_pair':[0,4]}

def cyclic_form_rank(n):
    pairs=list(itertools.combinations(range(n),2));idx={p:i for i,p in enumerate(pairs)}
    rows=[0]*len(pairs)
    for k in range(n):
        quad=[(k+i)%n for i in range(4)]
        for p,q in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
            a=idx[tuple(sorted((quad[p[0]],quad[p[1]])))];b=idx[tuple(sorted((quad[q[0]],quad[q[1]])))]
            rows[a]^=1<<b;rows[b]^=1<<a
    return gf2_rank(rows),sum(bool(z) for z in rows)

def main():
    import random
    rng=random.Random(20261211)
    out=[]
    for n,mod in MODULI.items():
        assert check_irreducible(mod,n)
        k=GF(n,mod)
        a=anf_of_trace(k)
        pairs,rows=flatten_rows(a,n)
        rr=gf2_rank(rows)
        assert rr==3*n-math.gcd(n,2)
        assert rr==cyclic_form_rank(n)[0]
        quartets=list(itertools.combinations(range(n),4))
        top=sum(a[sum(1<<j for j in t)]<<i for i,t in enumerate(quartets))
        assert top==SOURCE_TOP[n],(n,hex(top),hex(SOURCE_TOP[n]))
        hist=Counter()
        first_min=(n+1,None)
        for aa,bb in plane_rref(n):
            rr_plane=twoform_rank(aa,bb,n,pairs,rows)
            hist[rr_plane]+=1
            if rr_plane<first_min[0]:first_min=(rr_plane,(aa,bb))
        assert twoform_rank(*SOURCE_MIN_PAIR[n],n,pairs,rows)==first_min[0]
        assert sum(hist.values())==((1<<n)-1)*((1<<n)-2)//6
        # Fresh field-form and coefficient checks with nonbasis directions.
        for _ in range(100):
            vs=[rng.randrange(1<<n) for _ in range(4)]
            aa,bb,cc,dd=vs
            assert polar_from_values(k,vs)==moore4(k,vs)
            assert moore4(k,vs)==k.trace(k.mul(dd,lin(k,aa,bb,cc)))
        ex=binary_contraction_field_test(k,a)
        counts={j:sum(a[s] for s in range(1<<n) if s.bit_count()==j) for j in range(5)}
        rec={'n':n,'modulus':hex(mod),'anf_counts':counts,'fourth_flattening_rank':rr,
             'planes':sum(hist.values()),'contraction_rank_histogram':dict(sorted(hist.items())),
             'example_min_rank':min(hist), 'source_min_pair':SOURCE_MIN_PAIR[n],
             'top_quartic_hex':hex(top), 'extension_witness':ex}
        out.append(rec)
        print(json.dumps(rec,sort_keys=True),flush=True)
    for n in range(7,17):assert cyclic_form_rank(n)[0]==3*n-math.gcd(n,2)
    with open('trace15_checks.json','w') as f:json.dump({'results':out,'verified_cyclic_n_range':[7,16]},f,indent=2)
if __name__=='__main__':main()
