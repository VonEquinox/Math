"""Generic punctured-matrix denominator-certified lower-bound covers. If all genuinely unbalanced protected native points lie in D, every possible rank-one height is in Gamma_(F0 union D) with missing row identically zero. A dual scoring every such maximal rectangle at most 1 and all required cells above 10 excludes a width-ten witness simultaneously for EVERY subset of D. A target rotation fixing F0 preserves a numerical certificate, without requiring lift symmetry. A weak LP only records OPEN, unless covered by another certificate."""
from pent10_gamma_puncture import *
import multiprocessing,time
pdir=O/'gamma_cover';pdir.mkdir(exist_ok=True)
def test(d):return d,cert(d,pdir/('_'.join(map(str,d))+'.json'))
def main(n,np):
 root=sorted(ground);R=random.Random(441261+n);nd={}
 for d in combinations(root,n):
  if d not in nd:
   for z in stabilizer:nd[tuple(sorted(z[i]for i in d))]=d
 all0=sorted(set(nd.values()));need=set(all0);tested=set();attempt=Counter();op=set()
 def key(d):return min(tuple(sorted(z[i]for i in d))for z in stabilizer)
 def hit(d):
  return {nd[t]for t in combinations(d,n)}
 def apply(d,q):
  tested.add(d)
  if q>10:need.difference_update(hit(d))
  elif len(d)==n:op.add(d)
 for sub in [pdir,O/'gamma_pentsup',O/'gamma_pentline']:
  for f in sub.glob('*.json'):
   d=tuple(map(int,f.stem.split('_')))
   if len(d)>=n:
    try:q=F(json.loads(f.read_text())['q'])
    except Exception:continue
    apply(key(d),q)
 print('START',n,'all',len(all0),'literal',len(nd),'seed uncovered',len(need),flush=True)
 with multiprocessing.Pool(np)as pool:
  for gen in range(50000):
   temp=need-op;batch=[];w=temp.copy()
   if not w:break
   for j in range(np):
    if not w:break
    # Sample a few uncovered seed strata; greedily prefer shared actual supersets of highest uncovered yield.
    a=R.choice(sorted(w));nx=max(n,9-attempt[a]//2);L=[]
    for k in range(30):
     d=key(a+tuple(R.sample(sorted(ground-set(a)),nx-n)))
     if d in tested or d in batch:continue
     Q=hit(d)&w;L.append((len(Q),R.random(),d,Q))
    if not L:
     attempt[a]+=1
     if nx==n and key(a)in tested:op.add(a)
     w.discard(a);continue
    _,_,d,Q=max(L);batch.append(d);w-=Q;attempt[a]+=1
   if not batch:continue
   for d,q in pool.imap_unordered(test,batch):
    apply(d,q)
    print('PASS_COVER' if q>10 else 'WEAK',n,'mask','_'.join(map(str,d)),'size',len(d),'score',float(q),'uncovered',len(need),'explicit weak',len(need&op),flush=True)
 print('END',n,'uncovered',len(need),'weak',len(need&op),'total',len(all0),'certificates',len(tested),flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
