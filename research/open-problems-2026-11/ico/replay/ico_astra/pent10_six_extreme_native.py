"""Prioritize actual remaining D with 0,5,6 vertices on the fixed ten-stress support, then remaining true subsets in reverse covering order (distinct from the mass-template engine). Actual height certificates for supersets always suffice. All accepted successful proposals are rerun against the exact maxima."""
from pent10_gamma_puncture import *
import pent10_six_true_ledger as ll
import inspect
D=O/'mass';P=O/'gamma_protected6'
def todo():
 s=inspect.getsource(ll.main);s=s[:s.index(" print('PASS")]+ ' return [d for i,d in enumerate(D) if i not in A|Q]\n';a={};exec(s,ll.__dict__,a);return a['main'](False)
def run(k,n,batch):
 left=todo();ix=[d for d in sorted(left,reverse=True)if len(set(d)&ll.W0)in(0,5,6)];more=[d for d in sorted(left,reverse=True)if d not in set(ix)];ix+=more
 # deterministic true type shard based on the set itself; no duplicate issuing when queue refreshes
 ran=0
 for d in ix:
  p=P/('_'.join(map(str,d))+'.json')
  if p.exists() or sum((1<<i)for i in d)%n!=k:continue
  q=cert(d,p);print('TARGET',len(set(d)&ll.W0),d,q,'BOUND'if q>10 else'WEAK',flush=True);ran+=1
  if ran>=batch:return
if __name__=='__main__':run(*map(int,sys.argv[1:]))
