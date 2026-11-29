"""In a rank-two four-line-slot polar model the unique transverse opposite source pair contracts to one balanced virtual height v along the common line. On any four physical failed targets consisting of the two contraction defects D and two of the others F, v MUST be used at both F and cannot be used at D. Its nonbalanced positive sheets can exist only if the genuine Γ_D-linear row-support cut has larger dimension than Γ0 on that same support. Check all complete precomputed joint height chambers."""
from polar_rankone_four_line import S,O,ref,ker,h,G,prlist,reps
from polar_partial_gamma import info
import json,sys
from collections import Counter
from functools import lru_cache

def main():
 _,A,_,I=info();H0=ker(A);assert len(H0)==9;h0=list(zip(*H0));BASE={D:{}for D,s in reps(2)};which={}
 for t in BASE:
  for g in G:
   k=tuple(sorted(g[i]for i in t));which[k]=(t,next(v for v in G if all(v[g[i]]==i for i in range(32))))
 X0={}
 for D in BASE:
  rows=set(t for j in I if j not in D for t in I[j]);X0[D]=list(zip(*ker([a for i,a in enumerate(A)if i in rows])))
 @lru_cache(None)
 def number(D,r):
  x,y=which[D];r=sum(1<<y[32+i]for i in range(30)if r>>i&1);return diff(x,r)
 @lru_cache(None)
 def diff(D,r):
  z=[i for i in range(30)if not(r>>i&1)];hd=X0[D];d=len(hd[0])-len(ref([hd[i]for i in z])[0])-9+len(ref([h0[i]for i in z])[0]);assert 0<=d<=2;return d
 total=Counter();listout=[]
 for K,orb in reps(4):
  tag='_'.join(map(str,K));P=prlist(K);J=json.loads((h/f'polar_four_tree_{tag}.json').read_text());st=Counter();cases=[]
  for z in J['profiles']:
   ip=z['p'];p=P[ip];assert len(p) in (4,5)
   for n,(a,faces)in enumerate(z.get('face_tuples',[])):
    for l,t in enumerate(p):
     F=tuple(j for j in K if t>>j&1)
     if len(F)!=2:continue
     D=tuple(sorted(set(K)-set(F)));r,c=faces[l];delta=number(D,r);st[delta]+=1
     if delta:cases.append([ip,n,l,D,F,delta]);
  print('four target',K,'split marked faces by excess dimensions',dict(st),'surviving',len(cases),flush=True);total.update(st);listout.append([K,orb,cases]);
 (h/'polar_ranktwo_fourline_splitfaces.json').write_text(json.dumps(listout,separators=(',',':'))+'\n');print('PASS all real twin-split face necessity chambers by defect dimension',dict(total),flush=True)
if __name__=='__main__':main()
