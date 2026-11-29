"""A new converse independent of 4.8 million extreme rays. A width17 real four-failure model needs thirteen units of surplus over three actual native users per shared label. Any two actual shared endpoint masks meet in at most one OLD vertex; if same sign they are disjoint and if opposite they have just one possible weighted crossing. Enumerate compatible high-contact families. Modulo a split prime only discard rank FIVE symbolic stacks; all remaining terminal signatures reconstructed over Q(phi), so arbitrary real slopes and rank drops are safe."""
from original17_restrict_highfaces import *
from ten_seven_three_pair_box import F,sign
from itertools import combinations
from functools import lru_cache
P=251;root=118
def plus(H,v):
 v=list(v)
 for q,w in H:
  if v[q]:a=v[q];v=[(t-a*b)%P for t,b in zip(v,w)]
 if not any(v):return H
 q=next(i for i,t in enumerate(v)if t);a=pow(v[q],-1,P);v=tuple(t*a%P for t in v);return tuple(sorted([*((ix,tuple((t-x[q]*b)%P for t,b in zip(x,v)))for ix,x in H), (q,v)]))
def go():
 z=json.loads((h/'original17_true_highface_masks.json').read_text());L=sorted([(v['mask'],tuple(tuple(u)for u in v['h']))for v in z],key=lambda z:(-z[0].bit_count(),z));N=len(L);assert len({m for m,u in L})==N;W=[m.bit_count()-3 for m,u in L];Hmod=[[[((a+root*b)%P)for a,b in zip(v[::2],v[1::2])]for v in hs]for m,hs in L];C=[sum(1<<j for j,(b,v)in enumerate(L)if (a&b).bit_count()<=1)for a,u in L];stat=Counter();T=set()
 @lru_cache(None)
 def add(H,i):
  for v in Hmod[i]:
   H=plus(H,v)
   if len(H)>4:break
  return H
 def rec(R,H,Z,w):
  stat['visits']+=1
  if w>=13:T.add(Z);stat['raw crossing']+=1;return
  pp=[i for i in range(N)if R>>i&1]
  if sum(W[i]for i in pp)<13-w:return
  while R:
   a=R&-R;R^=a;i=a.bit_length()-1;H1=add(H,i)
   if len(H1)<5:rec(R&C[i],H1,Z+(i,),w+W[i])
 rec((1<<N)-1,(),(),0);print('all compatible physical high-face families reaching the 13 units, without impossible mod-rank-5 symbolic stacks',len(T),stat,flush=True)
 Q=set();by=Counter()
 for zz in T:
  hh=[tuple(zip(v[::2],v[1::2]))for i in zz for v in L[i][1]];pv,rr=ref(hh);rank=len(pv);by[rank]+=1
  if rank==5:continue
  Q.add(tuple(tuple(z)for z in rr[:rank]))
 print('PASS independently recomputed REAL highface feasible span dimension locus incl every allowed terminal signature',by,'distinct real subspaces by dimension',Counter(5-len(v)for v in Q),flush=True)
 out=[[[[str(a),str(b)]for a,b in v]for v in u]for u in sorted(Q)];(h/'original17_highface_candidate_spaces.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':go()
