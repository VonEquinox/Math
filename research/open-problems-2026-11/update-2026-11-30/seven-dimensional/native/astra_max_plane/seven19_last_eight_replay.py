"""No floating solver: cold replay both exhaustive slices of the final eight-cut graph.

The first slice is already cold proved. Invoke the full wrapper only when
the second slice's certificate directory covers its entire exact frontier;
otherwise the fail-open assertion prevents any final conclusion.
"""
from pathlib import Path
import os,sys,subprocess
from seven19_seed_price_replay import E
from seven19_c6_tail import cycles
from seven19_triple_tree import go

def run(work):
    W=Path(work);W.mkdir(exist_ok=True,parents=True)
    C=Path(__file__).resolve().parent/'certificate_examples'
    g=206598145
    G=tuple(e for i,e in enumerate(E)if g>>i&1)
    assert set(G)=={(0,1),(1,7),(2,3),(2,4),(3,6),(4,5),(5,7),(6,7)}
    assert len(cycles(G))==1
    go('replay',g,C/'seven19_c6_exact_tail/2',W/'exact7',7,3,2,1,0,0,0)
    go('replay',g,C/'seven19_satex_C6_ge8',W/'atleast8',7,3,3,1,2,1,1)
    print('PASS whole final 8-cut graph by exact 7 / at least 8 in the specified true five-dimensional quotient',g,flush=True)

if __name__=='__main__':
    run(sys.argv[1])
