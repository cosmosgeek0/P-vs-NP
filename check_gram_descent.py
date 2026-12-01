#!/usr/bin/env python3
"""Exact independent controls for original notebook entries 182--185.

Standard-library only.  All vector/matrix arithmetic is over F_2.  This
checker validates finite instances, not the quantified theorems.
Run: python3 check_gram_descent.py
"""
from itertools import combinations, product
from collections import deque
import json


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                break
    return len(pivots)


def independent(vectors):
    pivots, chosen = {}, []
    for original in vectors:
        v = original
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                chosen.append(original)
                break
    return chosen


def nullspace(rows, ncols):
    pivots = {}
    for v in rows:
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                break
    result = []
    for f in range(ncols):
        if f not in pivots:
            v = 1 << f
            for p in sorted(pivots):
                if (pivots[p] & v).bit_count() & 1:
                    v ^= 1 << p
            result.append(v)
    assert all((a & v).bit_count() % 2 == 0 for a in rows for v in result)
    assert len(result) + len(pivots) == ncols
    return result


def span(basis):
    values = [0]
    for b in basis:
        values += [x ^ b for x in values]
    return values


def pairs(n):
    p = list(combinations(range(n), 2))
    return p, {t: i for i, t in enumerate(p)}


def wedge(a, b, n):
    p, _ = pairs(n)
    return sum((((a >> i & 1) * (b >> j & 1)) ^
                ((a >> j & 1) * (b >> i & 1))) << k
               for k, (i, j) in enumerate(p))


def gamma(q, n):
    _, ix = pairs(n)
    def bit(i, j):
        return q >> ix[i, j] & 1
    return sum(((bit(i, j) * bit(k, l)) ^
                (bit(i, k) * bit(j, l)) ^
                (bit(i, l) * bit(j, k))) << t
               for t, (i, j, k, l) in enumerate(combinations(range(n), 4)))


def alt_rank(q, n):
    rows = [0] * n
    for t, (i, j) in enumerate(pairs(n)[0]):
        if q >> t & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return rank(rows)


def gram(columns, m):
    rows = [0] * m
    for u in columns:
        v = u
        while v:
            bit = v & -v
            rows[bit.bit_length()-1] ^= u
            v ^= bit
    return rows


def update(C, u):
    return [row ^ (u if u >> i & 1 else 0) for i, row in enumerate(C)]


def glen(C):
    r = rank(C)
    return r + int(r != 0 and not any(row >> i & 1 for i, row in enumerate(C)))


def tau(C, n):
    _, ix = pairs(n)
    return sum((((C[ix[i,j]] >> ix[k,l]) ^
                 (C[ix[i,k]] >> ix[j,l]) ^
                 (C[ix[i,l]] >> ix[j,k])) & 1) << t
               for t, (i,j,k,l) in enumerate(combinations(range(n), 4)))


def packed_symmetric(C):
    return sum(((C[i] >> j) & 1) << t
               for t, (i, j) in enumerate((i, j) for i in range(len(C))
                                         for j in range(i, len(C))))


def check_lempel():
    total = 0
    for m in range(1, 5):
        generators = [packed_symmetric(gram([u], m)) for u in range(1, 1 << m)]
        distances, queue = {0: 0}, deque([0])
        while queue:
            a = queue.popleft()
            for g in generators:
                b = a ^ g
                if b not in distances:
                    distances[b] = distances[a] + 1
                    queue.append(b)
        for a, distance in distances.items():
            C = [0] * m
            t = 0
            for i in range(m):
                for j in range(i, m):
                    if a >> t & 1:
                        C[i] ^= 1 << j
                        if i != j:
                            C[j] ^= 1 << i
                    t += 1
            assert distance == glen(C)
        total += len(distances)
    return total


def check_kernel_bases():
    result = []
    for n in range(4, 8):
        p, _ = pairs(n)
        us = [wedge(1 << i, 1 << j, n) for i, j in p]
        us += [wedge(1 << i, (1 << j) ^ (1 << k), n)
               for i in range(n) for j, k in combinations([j for j in range(n) if j != i], 2)]
        for i, j, k, l in combinations(range(n), 4):
            us += [wedge((1 << i) ^ (1 << l), (1 << j) ^ (1 << k), n),
                   wedge((1 << i) ^ (1 << k), (1 << j) ^ (1 << l), n)]
        assert all(gamma(u, n) == 0 for u in us)
        packed = [packed_symmetric(gram([u], len(p))) for u in us]
        dim = len(p) * (len(p)+1)//2 - len(list(combinations(range(n), 4)))
        assert len(us) == rank(packed) == dim
        result.append([n, dim])
    return result


def trap(s):
    n = 4*s + 4
    p, ix = pairs(n)
    good = (1 << ix[0,1]) ^ (1 << ix[2,3])
    qs = [good]
    cells = []
    for a in range(s):
        x0, x1 = 4+2*a, 5+2*a
        for b in range(s):
            y0, y1 = 4+2*s+2*b, 5+2*s+2*b
            aa, bb, cc, dd = [1 << ix[t] for t in [(x0,y0),(x0,y1),(x1,y0),(x1,y1)]]
            qs += [aa ^ dd, bb ^ cc]
            cells.append([aa ^ bb ^ cc ^ dd, aa ^ bb, cc ^ dd, aa ^ cc, bb ^ dd])
    return n, qs, cells


def check_traps():
    results = []
    for s in range(1, 4):
        n, qs, cells = trap(s)
        m, r = len(pairs(n)[0]), len(qs)
        C = gram(qs, m)
        target = gamma(qs[0], n)
        assert tau(C,n) == target and target != 0 and glen(C) == r
        in_space = span(qs)
        decomposable = [(v, u) for v, u in enumerate(in_space)
                        if u and alt_rank(u,n) == 2]
        for v, u in decomposable:
            assert v & 1 == 0
            assert all(((v >> (1+2*j)) ^ (v >> (2+2*j))) & 1 == 0 for j in range(s*s))
            assert gamma(u,n) == 0 and glen(update(C,u)) == r
        # Exhaustive affine span of all permitted neutral increments for s<=2.
        if s <= 2:
            increments = independent([packed_symmetric(gram([v], r)) for v, _ in decomposable])
            states = span(increments)
            for packed in states:
                K = [0]*r
                t = 0
                for i in range(r):
                    for j in range(i,r):
                        if packed >> t & 1:
                            K[i] ^= 1 << j
                            if i != j: K[j] ^= 1 << i
                        t += 1
                assert rank([K[i] ^ (1 << i) for i in range(r)]) == r
        else:
            states = []
        trajectory = [glen(C)]
        for moves in cells:
            before = glen(C)
            local = [before]
            for u in moves:
                assert gamma(u,n) == 0
                C = update(C,u)
                assert tau(C,n) == target
                local.append(glen(C))
            assert local == [before,before,before+1,before,before-1,before-2]
            trajectory += local[1:]
        assert glen(C) == 1 and max(trajectory) == r+1
        results.append({'s':s, 'rank':r, 'decomposable_in_column_space':len(decomposable),
                        'neutral_states_checked':len(states), 'escape_peak':max(trajectory)})
    return results


def circuit_reduction(n_inputs, gates):
    """Gate records (p,q,a0,a1,a2,a12); wire indices are zero based."""
    w = n_inputs + len(gates)
    assert w
    used = sorted({(p,q) for p,q,a0,a1,a2,a12 in gates if a12})
    nsmall = 1+w+len(used)
    zx = {pq:1+w+i for i,pq in enumerate(used)}
    equations = []
    for j, (p,q,a0,a1,a2,a12) in enumerate(gates):
        row = 1 << (1+n_inputs+j)
        for c, k in [(a0,0),(a1,1+p),(a2,1+q)]:
            if c: row ^= 1 << k
        if a12: row ^= 1 << zx[p,q]
        equations.append(row)
    equations.append(1 ^ (1 << w))
    small_basis = nullspace(equations,nsmall)
    if not any(v & 1 for v in small_basis):
        return None
    chosen = next(v for v in small_basis if v & 1)
    ebasis = [chosen] + [v ^ (chosen if v & 1 else 0) for v in small_basis if v != chosen]
    n = 2*w+2
    un = [(i,j) for i in range(w) for j in range(w) if (i,j) not in used]
    pad = (len(ebasis)+len(un)) & 1
    n += 2*pad
    pp, ix = pairs(n)
    hpos = ix[0,1]
    def embed(v):
        u = ((v & 1) << hpos)
        for i in range(w):
            if v >> (1+i) & 1:
                u ^= (1 << ix[1,2+i]) ^ (1 << ix[0,2+w+i])
        for pq,k in zx.items():
            if v >> k & 1:
                u ^= 1 << ix[2+pq[0],2+w+pq[1]]
        return u
    E = [embed(v) for v in ebasis]
    U = [1 << ix[2+i,2+w+j] for i,j in un]
    if pad: U.append(1 << ix[n-2,n-1])
    w1, ks = E[0], E[1:] + U
    qs = [w1] + [w1 ^ k for k in ks]
    assert len(qs)%2 == 0 and rank(qs) == len(qs)
    C = gram(qs,len(pp))
    R = 0
    for k in ks: R ^= k
    good = E[1:] + [w1^R,w1,R]
    Cgood = gram(good,len(pp))
    cleanup = gram(U,len(pp))
    assert all(x^y == z for x,y,z in zip(C,Cgood,cleanup))
    assert tau(C,n) == tau(Cgood,n)
    assert glen(C) == len(qs)
    assert len(good) <= 2*w+3
    return n,w,hpos,qs,C,good


def satisfying_count(n_inputs,gates):
    total = 0
    for inputs in product([0,1],repeat=n_inputs):
        values = list(inputs)
        for p,q,a0,a1,a2,a12 in gates:
            values.append(a0 ^ (a1 & values[p]) ^ (a2 & values[q]) ^ (a12 & values[p] & values[q]))
        total += values[-1]
    return total


def check_reductions():
    circuits = [(1,[])]
    circuits += [(2,[(0,1,*a)]) for a in product([0,1],repeat=4)]
    circuits += [(1,[(0,0,*a)]) for a in product([0,1],repeat=4)]
    cases, linear_no, tested_vectors = [], 0, 0
    for n_inputs,gates in circuits:
        expected = satisfying_count(n_inputs,gates)
        data = circuit_reduction(n_inputs,gates)
        if data is None:
            assert expected == 0
            linear_no += 1
            continue
        n,w,hpos,qs,C,good = data
        count = 0
        r = len(qs)
        for u in span(qs):
            tested_vectors += 1
            # Every decomposable direction in the column space is tested.
            if u and alt_rank(u,n) == 2:
                assert gamma(u,n) == 0
                improved = glen(update(C,u)) < glen(C)
                assert improved == bool(u >> hpos & 1)
                count += improved
        assert count == expected
        cases.append([n_inputs,len(gates),r,count,len(good)])
    # Exhaustively check outside-column-space directions on a small reduction.
    n,w,hpos,qs,C,good = circuit_reduction(1,[])
    W = set(span(qs))
    for u in range(1<<len(pairs(n)[0])):
        if u not in W:
            assert glen(update(C,u)) == glen(C)+1
    return {'instances':len(circuits),'nontrivial_instances':len(cases),
            'linear_no_branches':linear_no,'column_space_vectors_checked':tested_vectors,
            'count_and_rank_checks':'passed'}


def main():
    result = {'lempel_all_symmetric_orders_1_to_4':check_lempel(),
              'kernel_bases':check_kernel_bases(), 'traps':check_traps(),
              'circuit_reductions':check_reductions()}
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
