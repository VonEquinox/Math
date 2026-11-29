"""Cold replay of the FINAL TEN actual graph classes, not a replay of every old gate.

Dependencies: the upstream fixed frozen10 and all lower-dimensional theorems
in SEVEN19_END_TO_END_SCOPE_AUDIT_ZH.md. No numerical optimizer is called.
"""
from pathlib import Path
from collections import Counter
import argparse,json,contextlib,sys
from seven19_triple_tree import go
A=Path(__file__).resolve().parent
P=A/'certificate_examples'
BANK={
    50628672:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    201916936:('seven19_signed_loss', (7,3,0,1,2,1,1,8)),
    206578176:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    206962688:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    211845632:('seven19_complete_no8', (7,3,0,1,4,1,1,8)),
    218400768:('seven19_complete_no8', (7,3,0,1,4,1,1,8)),
    111480832:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    184844420:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    206598144:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
    206700808:('seven19_saturated_exchange', (7,3,0,1,2,1,1)),
}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('work');p.add_argument('graphs',nargs='*',type=int);p.add_argument('--alternate-quad',action='store_true')
    u=p.parse_args();w=Path(u.work)
    frozen=json.loads((P/'seven19_promotion/frozen10.json').read_text())
    graph0={int(g)for g,n,_ in (l.split()for l in (A/'verification_logs/frozen_atlas83.tsv').read_text().splitlines())if int(n)>=6}
    valid=graph0-set(frozen['closed']);assert valid==set(BANK) and len(valid)==frozen['remaining']==10
    G=u.graphs or sorted(valid)
    assert set(G)<=valid and len(G)==len(set(G))
    w.mkdir(parents=True,exist_ok=True)
    for g in G:
        d,flags=BANK[g]
        if g==218400768 and u.alternate_quad:
            d='seven19_quad_capacity';flags=(*flags,1)
        out=w/f'graph-{g}'
        assert not out.exists(),'Use a fresh independent work directory for each replay'
        with (w/f'cold-{g}.log').open('w')as f,contextlib.redirect_stdout(f):
            # Some subprocess logs print directly to original stdout. The
            # Python tree's whole-graph end assertion is independently saved.
            go('replay',g,P/d/str(g),out,*flags)
        last=(w/f'cold-{g}.log').read_text().splitlines()[-1]
        assert last.startswith(f'six/five/four full {g} ') and last.endswith(' 0 UNDECIDED')
        print(last,flush=True)
    print('PASS',len(G),'complete real graph trees out of final ten;',len(valid-set(G)),'not requested here.',flush=True)
if __name__=='__main__':
    main()
