"""Exact controls accompanying the source-membership manuscript.

Sections 1, 2 and 4 replay recovered original project code unchanged:
research-state.txt v20, ENTRY259 and ENTRY258; P vs NP.md v30, Section 0.
They test sparse-index extraction and chart constructions, not asymptotic
circuit minimality, nonuniform seed construction, or P versus NP.
Section 3 is a newly reconstructed all-B2 slack and collision-bound check.
Python 3 standard library only. Run: python3 source_membership_checks.py
"""

# 1. Original ENTRY259 checker.
"""Finite logical check of the paid sparse-vector compaction construction.

This checks indexing, padding, inactive ranks, and overflow.  It does not
test the asymptotic circuit cost of the primary multiselection theorem.
"""

from itertools import product


def compact(bits, capacity):
    width = max(1, (len(bits) - 1).bit_length())
    padded = 1 << width
    levels = [None] * (width + 1)
    levels[width] = list(bits) + [0] * (padded - len(bits))
    for h in range(width - 1, -1, -1):
        child = levels[h + 1]
        levels[h] = [child[2 * j] + child[2 * j + 1]
                     for j in range(1 << h)]
    total = levels[0][0]
    selected = []
    for j in range(1, capacity + 1):
        node, rank = 0, j
        for h in range(width):
            w = width - h
            packed = []
            for v in range(1 << h):
                left = levels[h + 1][2 * v]
                packed.extend((left >> b) & 1 for b in range(w))
            address = node * w
            assert 0 <= address <= len(packed) - w
            count = sum(packed[address + b] << b for b in range(w))
            if rank <= count:
                node *= 2
            else:
                node = 2 * node + 1
                rank -= count
            assert 0 <= node < (1 << (h + 1))
            assert rank >= 1
        if j <= total:
            assert rank == 1
            assert node < len(bits)
            selected.append(node)
    return total > capacity, selected


cases = 0
active_outputs = 0
for dimension in range(1, 13):
    for bits in product((0, 1), repeat=dimension):
        expected = [i for i, b in enumerate(bits) if b]
        for capacity in range(dimension + 1):
            overflow, result = compact(bits, capacity)
            assert overflow == (len(expected) > capacity)
            assert result == expected[:capacity]
            cases += 1
            active_outputs += len(result)
print({"cases": cases, "active_outputs": active_outputs,
       "dimensions": "1..12", "result": "all passed"})

# 2. Original Section 0 chart checker.
from itertools import combinations
from math import comb, ceil, log2

def mxor(A,B): return A.symmetric_difference(B)
def mand(A,B):
    out=set()
    for x in A:
        for y in B:
            z=x|y
            if z in out: out.remove(z)
            else: out.add(z)
    return out

def check(d):
    n=2**d; s=d*d; q=s+1; p=d-1
    a=d//2; b=d-a
    # 0,...,d: d+1 base variables; rest p blocks A_i, B_i
    ofs=d+1
    A=[];B=[]
    for i in range(p):
        A.append(tuple(range(ofs,ofs+a))); ofs+=a
        B.append(tuple(range(ofs,ofs+b))); ofs+=b
    assert ofs==q<=n
    def mono(T): return 1*sum(1<<i for i in T)
    R=tuple(range(d-1)); x=d-1; y=d
    base={mono(R+(x,)),mono(R+(y,))}
    U=[mono(t) for t in A]; V=[mono(t) for t in B]
    F0=set(base)|{U[i]|V[i] for i in range(p)}
    pairs=list(combinations(range(p),2))
    cross=[(i,j) for i in range(p) for j in range(p) if i!=j]
    masks={e:U[e[0]]|V[e[1]] for e in cross}
    assert len(set(masks.values()))==len(cross)
    def support(toggles): return F0.symmetric_difference({masks[e] for e in toggles})
    # A positive read-once polynomial whose homogeneous layer contains all variables
    # has P4-free cooccurrence graph. We check four specific chosen representatives.
    for toggles in [()] + [(e,) for e in cross] + list(combinations(cross,2)):
        Q=support(toggles)
        for mon in Q:
            assert mon.bit_count()==d
        active=set(i for mon in Q for i in range(q) if mon>>i&1)
        assert len(active)==q
        good=(len(toggles)==0 or (len(toggles)==2 and toggles[0]==toggles[1][::-1]))
        bits={e: int(e in toggles) for e in cross}
        cheap=all(bits[i,j]==bits[j,i] for i,j in pairs)
        assert cheap==good
        if not good:
            # locate directed cross edge lacking reciprocal
            i,j=next((i,j) for i,j in toggles if (j,i) not in toggles)
            reps=[A[i][0],B[i][0],A[j][0],B[j][0]]
            adj=lambda r,s: any((mon>>r&1) and (mon>>s&1) for mon in Q)
            # path B_i--A_i--B_j--A_j ; non-path pair edges absent
            assert adj(reps[1],reps[0]) and adj(reps[0],reps[3]) and adj(reps[3],reps[2])
            assert not adj(reps[1],reps[3]) and not adj(reps[0],reps[2]) and not adj(reps[1],reps[2])
    # Build exact symbolic s-gate source for base or a reciprocal pair.
    class Circuit:
        def __init__(self):
            self.w=[{1<<i} for i in range(q)]; self.g=[]
        def gate(self,op,u,v):
            out=mxor(self.w[u],self.w[v]) if op=='XOR' else mand(self.w[u],self.w[v])
            self.g.append((op,u,v)); self.w.append(out); return len(self.w)-1
        def prod(self,indices):
            v=indices[0]
            for j in indices[1:]: v=self.gate('AND',v,j)
            return v
        def xors(self,vs):
            v=vs[0]
            for j in vs[1:]:v=self.gate('XOR',v,j)
            return v
    for rpair in [None]+pairs:
        C=Circuit(); left=C.prod(list(R)); pair=C.gate('XOR',x,y); basewire=C.gate('AND',left,pair)
        uw=[C.prod(list(AA)) for AA in A]; vw=[C.prod(list(BB)) for BB in B]
        ts=[]
        for z in range(p):
            if rpair is None or z not in rpair: ts.append(C.gate('AND',uw[z],vw[z]))
        if rpair is not None:
            i,j=rpair
            a1=C.gate('XOR',uw[i],uw[j]);b1=C.gate('XOR',vw[i],vw[j]);ts.append(C.gate('AND',a1,b1))
        output=C.xors([basewire]+ts)
        expected=support(()) if rpair is None else support(((rpair[0],rpair[1]),(rpair[1],rpair[0])))
        assert C.w[output]=={m for m in expected}
        assert len(C.g)==s,(d,rpair,len(C.g),s)
    # Independent path-style four-block compiler, replacing exactly two matched terms.
    for i,j in cross:
        C=Circuit(); left=C.prod(list(R)); pair=C.gate('XOR',x,y); basewire=C.gate('AND',left,pair)
        uw=[C.prod(list(AA)) for AA in A]; vw=[C.prod(list(BB)) for BB in B]
        terms=[]
        for z in range(p):
            if z!=i and z!=j: terms.append(C.gate('AND',uw[z],vw[z]))
        bridge=C.gate('XOR',vw[i],vw[j]); mid=C.gate('AND',uw[i],bridge)
        tail=C.gate('AND',uw[j],vw[j]); special=C.gate('XOR',mid,tail)
        terms.append(special)
        output=C.xors([basewire]+terms)
        assert C.w[output]==support(((i,j),))
        assert len(C.g)==s+1,(d,i,j,len(C.g),s+1)
    m=p*(p-1); k=comb(p,2)
    print({'n':n,'d':d,'s':s,'active_originals':q,'toggle_bits':m,'care_points':1+m+comb(m,2), 'yes_care_points':1+k,'no_care_points':m+comb(m,2)-k,'classifier_gates':m-1,'paid_yes_source_gates':s,'single_toggle_min_gates':s+1})
for d in [5,6,7,8]: check(d)


# 3. Reconstructed checks; not claimed to be recovered historical code.
from fractions import Fraction
from random import Random

def check_gate_slacks():
    checked = 0
    for phi in range(16):
        def evaluate(a, b):
            return (phi >> (a + 2*b)) & 1
        for a in range(2):
            for b in range(2):
                for p in range(2):
                    for q in range(2):
                        e = int(evaluate(a,b) != evaluate(p,q))
                        slack = int(p != a) + int(q != b) - e
                        assert slack >= 0
                        assert e == int(p != a) + int(q != b) - slack
                        checked += 1
    return checked

def check_shared_dags():
    rng=Random(20261202)
    pairs=0
    for trial in range(300):
        n=4
        gates=[]
        for j in range(1+trial%8):
            gates.append((rng.randrange(16),rng.randrange(n+2+j),rng.randrange(n+2+j)))
        def values(x):
            v=[(x>>i)&1 for i in range(n)]+[0,1]
            for phi,p,q in gates:
                v.append((phi>>(v[p]+2*v[q]))&1)
            return v
        val=[values(x) for x in range(1<<n)]
        for a in range(1<<n):
            if val[a][-1]: continue
            load=[0]*len(val[a]); load[-1]=1
            for j in reversed(range(len(gates))):
                _,p,q=gates[j]; w=n+2+j
                load[p]+=load[w]; load[q]+=load[w]
            denominator=1<<len(gates)
            assert max(load[:n])<=denominator
            for b in range(1<<n):
                if not val[b][-1]: continue
                h=(a^b).bit_count()
                total=sum((denominator-load[i])*int(val[a][i]!=val[b][i]) for i in range(n))
                for j,(phi,p,q) in enumerate(gates):
                    w=n+2+j
                    slack=int(val[a][p]!=val[b][p])+int(val[a][q]!=val[b][q])-int(val[a][w]!=val[b][w])
                    assert slack>=0
                    total += load[w]*slack
                assert total==denominator*h-1
                pairs+=1
    return pairs

def check_component_correction():
    # t disjoint 4-cycles: an even 8-edge set is exactly two entire cycles.
    t=10**12; girth=4; edges=vertices=4*t; degree=2; w=8
    actual=Fraction(comb(t,2),comb(edges,w))
    erroneous=vertices*Fraction(2*degree*w,edges)**w
    corrected=vertices**(w//girth)*Fraction(2*degree*w,edges)**w
    assert actual>erroneous
    assert actual<=corrected
    return {'disjoint_cycles':t,'support_weight':w,'dropped_component_factor_is_false':True}

print({'all_B2_slack_cases':check_gate_slacks(),
       'shared_DAG_cross_pairs':check_shared_dags(),
       'collision_correction':check_component_correction()})


# 4. Original ENTRY258 minimum-layer and pair-section checker.
"""Finite checks of the read-once minimum-layer obstruction; no asymptotic claim."""
from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def arithmetic(mask):
    if mask & (mask - 1) == 0:
        return {frozenset((mask,))}
    ans = set()
    low = mask & -mask
    a = (mask - 1) & mask
    while a:
        b = mask ^ a
        if b and a & low:
            for u in arithmetic(a):
                for v in arithmetic(b):
                    ans.add(u | v)
                    ans.add(frozenset(i | j for i in u for j in v))
        a = (a - 1) & mask
    return ans


def anf(tt, n):
    coeff = [(tt >> i) & 1 for i in range(1 << n)]
    for j in range(n):
        for i in range(1 << n):
            if i & (1 << j):
                coeff[i] ^= coeff[i ^ (1 << j)]
    return frozenset(i for i, c in enumerate(coeff) if c)


def readonce_boolean(n):
    allbits = (1 << (1 << n)) - 1
    leaves = [sum(1 << i for i in range(1 << n) if i & (1 << j)) for j in range(n)]

    @lru_cache(None)
    def build(mask):
        if mask & (mask - 1) == 0:
            x = leaves[mask.bit_length() - 1]
            return {0, allbits, x, x ^ allbits}
        ans = set()
        low = mask & -mask
        a = (mask - 1) & mask
        while a:
            b = mask ^ a
            if b and a & low:
                for x in build(a):
                    for y in build(b):
                        quadrants = ((x ^ allbits) & (y ^ allbits),
                                     x & (y ^ allbits),
                                     (x ^ allbits) & y, x & y)
                        vals = [0]
                        for q in quadrants:
                            vals += [z | q for z in vals]
                        ans.update(vals)
            a = (a - 1) & mask
        return ans
    return build((1 << n) - 1)


catalog = readonce_boolean(4)
layer_checks = 0
for tt in catalog:
    p = anf(tt, 4) - {0}
    if not p:
        continue
    order = min(i.bit_count() for i in p)
    first = frozenset(i for i in p if i.bit_count() == order)
    support = 0
    for i in first:
        support |= i
    # Test the precise hypothesis: every original variable appears in the first layer.
    if support == 15:
        assert first in arithmetic(15), (tt, first)
        layer_checks += 1

p4 = frozenset((0b0011, 0b0101, 0b1100))
assert p4 not in arithmetic(15)
completions = sum(1 for tt in catalog if frozenset(i for i in anf(tt, 4) if i.bit_count() <= 2) == p4)
assert completions == 0

gadget_checks = 0
# Disjoint degree-d focal supports, with balanced four-part splits.
for d in (2, 3):
    for a_size in range(1, d):
        sizes = (a_size, d - a_size, d - a_size, a_size)  # A,B,C,D
        groups, pos = [], 0
        for size in sizes:
            groups.append(((1 << size) - 1) << pos)
            pos += size
        A, B, C, D = groups
        base = {A | B, C | D}
        for x, y in ((0, 0), (1, 0), (0, 1), (1, 1)):
            poly = frozenset(base ^ ({A | C} if x else set()) ^ ({B | D} if y else set()))
            in_ro = poly in arithmetic((1 << (2 * d)) - 1)
            assert in_ro == (x == y), (d, a_size, x, y, poly)
            gadget_checks += 1

# Overlap construction: R,A,B,D, with |D|=|R|.
for d in (2, 3):
    for r in range(1, d):
        sizes = (r, d - r, d - r, r)
        groups, pos = [], 0
        for size in sizes:
            groups.append(((1 << size) - 1) << pos)
            pos += size
        R, A, B, D = groups
        base = {D | A, D | B}
        for x, y in ((0, 0), (1, 0), (0, 1), (1, 1)):
            poly = frozenset(base ^ ({R | A} if x else set()) ^ ({R | B} if y else set()))
            used = 0
            for term in poly:
                used |= term
            in_ro = poly in arithmetic(used)
            assert in_ro == (x == y), (d, r, x, y, poly)
            gadget_checks += 1

print({'readonce_B2_functions_n4': len(catalog),
       'all_variables_in_minimum_layer_checks': layer_checks,
       'P4_low_degree_readonce_completions': completions,
       'degree2_and3_gadget_cases': gadget_checks,
       'arithmetic_readonce_polynomials_n6': len(arithmetic(63)),
       'status': 'all checks passed'})
