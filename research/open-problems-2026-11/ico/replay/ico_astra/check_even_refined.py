"""Direct exact independent verification of 3-weight dual for rank-one facet-midpoint shore, no input of representative catalogue."""
from even_rank_one import *
from near_symmetric_support import E,ix
def check():
 S=load(False);t=json.loads((here/'even_refined_dual0.json').read_text());terms=[]
 for ps,w in t['terms']:
  ps=tuple(map(tuple,ps))
  if len(ps)==2:
   (i,j),(a,b)=ps;assert sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0
  arr=sorted({tuple(sorted((g[i],g[32+j])for i,j in ps))for g in G});terms.append((w,arr));print('orbit',ps,'size',len(arr),'weight',w,flush=True)
 sm=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in S];pool={(1<<30)-1}
 for a in sm:pool|={a&b for b in pool}
 # Enumerate 2^16 sign choices for zero rows independently instead of scanning every original rectangle.
 # For all maximal rectangles whose row hits each opposite facet pair, choose one active row in each pair. Their common columns are an upper bound; add rows subsequently.
 pool1=set()
 for mask in range(1<<len(road)):
  b=(1<<30)-1
  for h,p in enumerate(road):b&=sm[p[(mask>>h)&1]]
  if b:pool1.add(b)
 starters_len=len(pool1)
 for row in sm:pool1|={a&row for a in pool1}
 pool1.discard(0);seen=[];big=0;arg=None
 for b in pool1:
  a=sum(1<<i for i,v in enumerate(sm)if b&v==b);assert full(a,road);seen.append((a,b));h=0
  for w,ps in terms:
   h+=w*sum(any((a>>i&1)and(b>>j&1)for i,j in s)for s in ps)
  if h>big:big=h;arg=[a,b]
 needs=sum(w*sum(map(len,ps))for w,ps in terms);assert (len(seen),big,needs)==(4356,67,780)
 print('direct full-side enumeration',starters_len,'upper column sets, closed to',len(seen),'full-family rectangles; demand',needs,'one-label max',big,'>11:',needs>11*big,'argmax',arg,flush=True)
if __name__=='__main__':check()
