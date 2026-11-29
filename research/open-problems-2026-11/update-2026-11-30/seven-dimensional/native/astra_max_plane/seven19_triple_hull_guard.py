"""Exact multigraph hull on each true three-edge contraction of a 19-row cover.

For a girth >= 5 true-cut graph, a triple of distinct edges contracts to a
4-cube and removes exactly those three original cuts. Use the finite catalogue
of 16-sheet 4D 7-covers; any actual 15-sheet restriction can be padded with a
noncut. Known cut multiplicities, unlike ordinary simple graph masks, survive.
"""
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import sys
import numpy as np
from seven19_seed_price_replay import E, CUT, cube
from seven19_grid_twofold_checker import blocks

P = Path(__file__).resolve().parent.parent / 'true4d' / '4d16graphs.tsv'
P15 = P.parent / 'check' / '15_8to12.tsv'
E4 = list(combinations(range(5), 2))
MAPS = [tuple(E4.index(tuple(sorted((p[i], p[j])))) for i, j in E4)
        for p in permutations(range(5))]

@lru_cache(None)
def roots(m=16):
    seen = set()
    assert m in (15,16)
    for raw in (P if m==16 else P15).read_text().splitlines():
        c, g, orbit, yes, *noncuts = map(int, raw.split())
        if not yes:
            continue
        counts = [(g >> (2*i)) & 3 for i in range(10)]
        assert c == sum(counts) and len(noncuts) == m-c
        C = [sum(1 << (s-1) for s in range(1, 16) if (s >> i ^ s >> j) & 1)
             for i, j in E4]
        assert min(sum(v*(h >> s & 1) for v, h in zip(counts, C))
                   + sum(h >> s & 1 for h in noncuts) for s in range(15)) >= 7
        orb = {sum(counts[i] << (2*q[i]) for i in range(10)) for q in MAPS}
        assert len(orb) == orbit and seen.isdisjoint(orb)
        seen.update(orb)
    assert len(seen) == {15:331,16:53391}[m]
    return np.array(sorted(seen), dtype=np.uint32)

@lru_cache(None)
def hull(m=16):
    A = np.zeros(1 << 20, dtype=bool)
    A[roots(m)] = 1
    for i in range(10):
        z = 1 << (2*i)
        B = A.reshape(-1,4,z)
        for j in (2,1,0):
            B[:,j] |= B[:,j+1]
    return A

@lru_cache(None)
def explicit(g,m=16):
    v = roots(m)
    for i in range(10):
        k = (g >> (2*i)) & 3
        if k:
            v = v[((v >> (2*i)) & 3) >= k]
    return bool(v.size)

@lru_cache(None)
def local(d):
    b = [v[0] for v in blocks(d)]
    assert len(b) == 5 and d.bit_count() == 15
    return [d & CUT[tuple(sorted((b[i], b[j])))] for i, j in E4]

def test_partition(d, all_rows, cold=False):
    forbidden = set()
    h, h15 = hull(), hull(15)
    C = local(d);hits = [d&q for q in all_rows];vanish=hits.count(0)
    assert vanish>=3
    if vanish>4:return ('four-dimensional loss exceeds four',d),forbidden
    c=[hits.count(q) for q in C]
    if max(c)>3:return ('four-dimensional repeated cut',d),forbidden
    g=sum(v<<(2*i)for i,v in enumerate(c));m=19-vanish
    A=h if m==16 else h15
    if cold:assert A[g]==explicit(g,m)
    if not A[g]:return ('four-dimensional cut multigraph has no extension',d,g),forbidden
    if vanish==3:
        if cold:assert h15[g]==explicit(g,15)
        if not h15[g]:forbidden.add(d)
    for i,k in enumerate(c):
        plus=g+(1<<(2*i))
        permitted=k<3 and A[plus]
        if cold and k<3:assert permitted==explicit(plus,m)
        if not permitted:forbidden.add(d^C[i])
    return None,forbidden

def test(G, S, cold=False, extra=()):
    G=tuple(G);all_rows=tuple(CUT[e]for e in G)+tuple(S)
    domains=set(extra);forbidden=set()
    for e in combinations(G,3):
        d=cube
        for v in e:d&=cube^CUT[v]
        assert sum(not (d&CUT[v])for v in G)==3
        domains.add(d)
    for d in sorted(domains):
        reason,F=test_partition(d,all_rows,cold)
        if reason:return reason,forbidden
        forbidden|=F
    return None, forbidden

if __name__ == '__main__':
    import json
    from collections import Counter
    S, R = [Path(v) for v in sys.argv[1:]]
    excluded = set(json.loads(R.read_text())['closed'])
    out = Counter()
    for line in S.read_text().splitlines():
        g, p, _ = map(int,line.split())
        if p < 6 or g in excluded:
            continue
        E0 = [e for i,e in enumerate(E) if g>>i&1]
        why, F = test(E0, [], True)
        print(g, p, len(F), why, flush=True)
        out[p] += len(F)
    print('total native triple-fold prohibited masks:', sorted(out.items()), flush=True)
