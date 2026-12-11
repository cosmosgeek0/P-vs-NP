"""Finite independent checks of the extracted identities (entries 194, 196).
Not a proof, not a search for new results; uses only the Python standard library.
"""
from itertools import combinations
from math import comb
from random import Random
import json


def subsets(n, k):
    return [sum(1 << i for i in s) for j in range(min(n, k)+1)
            for s in combinations(range(n), j)]


def weight(n, t):
    return sum(comb(n-t, j) for j in range(5-t)) % 2


def mobius(values, n):
    a = list(values)
    for i in range(n):
        for s in range(1 << n):
            if (s >> i) & 1:
                a[s] ^= a[s ^ (1 << i)]
    return a


def xor_sum(it):
    return sum(it) % 2


def rank(rows):
    piv = {}
    for row in rows:
        while row:
            j = row.bit_length()-1
            if j not in piv:
                piv[j] = row
                break
            row ^= piv[j]
    return len(piv)


def main():
    rng = Random(194196)
    counts = dict(jet_checks=0, functional_checks=0, point_witness_checks=0,
                  graph_anf_checks=0, full_hankel_rank_checks=0,
                  triangular_minor_checks=0, easy_witness_checks=0,
                  ordered_minor_entries=0)
    result = {}
    # Recover local jets in two independent ways: finite differences of truth
    # values, and evaluation of the formal derivatives of the full ANF.
    for n in range(4, 9):
        small = subsets(n, 4)
        for _ in range(30):
            values = [rng.randrange(2) for _ in range(1 << n)]
            anf = mobius(values, n)
            assert xor_sum(anf[s] for s in small) == xor_sum(
                values[s]*weight(n, s.bit_count()) for s in small)
            counts['functional_checks'] += 1
            a = rng.randrange(1 << n)
            jets = {}
            for s in subsets(n, 3):
                diff = xor_sum(values[a ^ t] for t in subsets(n, n) if t & s == t)
                formal = xor_sum(c for m, c in enumerate(anf)
                                 if m & s == s and (m ^ s) & a == (m ^ s))
                assert diff == formal
                jets[s] = diff
                counts['jet_checks'] += 1
            for t in subsets(n, 3):
                assert values[a ^ t] == xor_sum(v for s, v in jets.items() if s & t == s)
        for z in small:
            values = [int(x == z) for x in range(1 << n)]
            anf = mobius(values, n)
            assert xor_sum(anf[s] for s in small) == weight(n, z.bit_count())
            for s in small:
                assert anf[s] == int(z & s == z)
            counts['point_witness_checks'] += 1
    # Direct truth-table evaluation of every graph-factor function at n=4,5.
    for n in (4, 5):
        edges = [sum(1 << i for i in e) for e in combinations(range(n), 2)]
        esets = [sum(1 << i for i,e in enumerate(edges) if e & t == e)
                 for t in range(1 << n)]
        vals = []
        for g in range(1 << len(edges)):
            truth = [int(not (g & e)) for e in esets]
            anf = mobius(truth, n)
            ell = xor_sum(anf[s] for s in subsets(n, 4))
            assert ell == xor_sum(truth[s] * weight(n,s.bit_count()) for s in subsets(n,4))
            vals.append(ell)
            counts['graph_anf_checks'] += 1
        # Packed full graph-union matrix.
        rows = [sum(vals[g | h] << h for h in range(len(vals))) for g in range(len(vals))]
        dn = (weight(n,0)+n*weight(n,1))%2 + sum(weight(n,t)*comb(n,t) for t in range(2,5))
        assert rank(rows) == dn
        counts['full_hankel_rank_checks'] += 1
        result[f'full_hankel_rank_n{n}'] = dn
    # Independent containment minor, explicit union values and easy-witness ANF.
    minor_ranks = []
    for n in range(4, 13):
        small = subsets(n,4)
        selected = [s for s in small if s.bit_count() >= 2 and weight(n,s.bit_count())]
        c = (weight(n,0)+n*weight(n,1)) % 2
        if c:
            selected = [0]+selected
        rows_u = [sum(int(s & t == s) << j for j,s in enumerate(selected)) for t in selected]
        rows_h = [sum(((u & v).bit_count()%2) << j for j,v in enumerate(rows_u)) for u in rows_u]
        assert rank(rows_h) == len(selected)
        minor_ranks.append(len(selected))
        counts['triangular_minor_checks'] += 1
        # Each size gives all relabelled cases. Use a direct graph predicate.
        for k in range(5):
            t = (1 << k)-1
            N = ((1 << n)-1) ^ t
            truth = [int(x & t == x or x.bit_count() == 1) for x in range(1 << n)]
            anf = mobius(truth,n)
            for s in small:
                j = (s & N).bit_count(); i = (s & t).bit_count()
                assert anf[s] == (int(i == 0)+j)%2
                predicted = ((i==0 and j in (0,2,4)) or (i==1 and j in (1,3))
                             or (i in (2,3) and j==1))
                assert anf[s] == predicted
            counts['easy_witness_checks'] += 1
    result['minor_ranks_n4_through_n12'] = minor_ranks
    # Expand the graph-factor statistic as a polynomial in the edge presence
    # bits of the four-partite graph, and check the exact identity submatrix.
    for m in range(1,5):
        n = 4*m
        edges = [(i,j) for i,j in combinations(range(n),2) if i//m != j//m]
        ids = {e:k for k,e in enumerate(edges)}
        def edge_bit(a,b):
            return 1 << ids[tuple(sorted((a,b)))]
        coeff = set()
        for t in subsets(n,4):
            if not weight(n,t.bit_count()):
                continue
            mask = sum(1<<i for i,(a,b) in enumerate(edges) if (t>>a)&1 and (t>>b)&1)
            s = mask
            while True:
                coeff.symmetric_difference_update([s])
                if not s: break
                s = (s-1)&mask
        from itertools import product
        quads = list(product(*(range(j*m,(j+1)*m) for j in range(4))))
        pref = [edge_bit(a,b)|edge_bit(c,d) for a,b,c,d in quads]
        suff = [edge_bit(a,c)|edge_bit(a,d)|edge_bit(b,c)|edge_bit(b,d) for a,b,c,d in quads]
        for i,a in enumerate(pref):
            for j,b in enumerate(suff):
                assert ((a|b) in coeff) == (i==j)
                counts['ordered_minor_entries'] += 1
    result['checks'] = counts
    result['scope'] = 'Exact finite identities only. The all-size proofs are in the note.'
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
