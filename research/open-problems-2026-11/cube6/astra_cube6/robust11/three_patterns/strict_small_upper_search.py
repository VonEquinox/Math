"""Attempt affirmative covers, allowing true real maximal rows including nonunit ones; store only direct integer-dot verified hits."""
from pathlib import Path
from collections import Counter
from itertools import permutations,combinations
import json,sys,random,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
p=Path(__file__).resolve().parent;out=p/'positive_real_spectrum';out.mkdir(exist_ok=True);q=3
exec((p/'native_pair_spectrum.py').read_text().split('for name,gs in')[0].split('def gen(gs):')[1].split('a=cy(0,1)')[0].join([])) if False else None
def gen(gs):
 S={tuple(range(7))};O=set()
 while O!=S:O=set(S);S.update(tuple(v[i]for i in g)for v in O for g in gs)
 return sorted(S)
def cy(*x):
 t=list(range(7))
 for i,j in zip(x,x[1:]+x[:1]):t[i]=j
 return tuple(t)
def mu(g,h):return tuple(g[i]for i in h)
a=cy(0,1);b=cy(2,3);c=cy(2,3,4,5,6);d=mu(cy(3,6),cy(4,5));e=cy(2,3,4,5);f=cy(2,3,4)
G0=[('AD5',(a,c,d)),('D5',(c,d)),('AC5',(a,c)),('C5',(c,)),('AS4',(a,b,e)),('S4',(b,e)),('AC4',(a,e)),('C4',(e,)),('S2S3',(b,f,cy(5,6))),('A3C3',(a,f,cy(5,6))),('AS3',(a,b,f)),('E',(f,mu(a,cy(5,6)))),('A2B2C2',(a,b,cy(4,5))),('S3',(b,f)),('C3',(f,)),('A2B2',(a,b)),('B2C2',(b,cy(4,5))),('A2',(a,)),('Mix2',(mu(a,cy(2,3)),)),('B2',(b,))]
CX=np.array([[(s>>j)&1 for j in range(6)]for s in range(64)],np.int16);WV=np.array([int((0,10,2,1)[min(s.bit_count(),7-s.bit_count())])for s in range(64)],np.int16);V=[s for s in range(1,64)if s!=3]
sh=set()
for l in (p.parents[2]/'astra_clifton4'/'real_orbits6.tsv').read_text().splitlines():
 t=list(map(int,l.split()));den=t[0];v=t[1:7]+[2*den-sum(t[1:7])];sh.add((den,tuple(sorted(v))))
assert len(sh)==243
def point(s,g):
 t=sum(1<<g[i]for i in range(6)if s>>i&1);return t^127 if t>63 else t
D5=[]
for d0,cc in sorted(sh):
 for pair in set(combinations(cc,2)):
  L=list(cc);L.remove(pair[0]);L.remove(pair[1]);O={a+b for a in permutations(pair)for b in permutations(L)}
  h=(CX@np.array(next(iter(O))[:6],dtype=np.int16)==d0);loss=60-int(WV@h);D5.append((d0,loss,tuple(sorted(O))))
assert sum(len(rr)for d0,w,rr in D5)==223559
jobs=[(2,6),(3,8),(4,10),(4,11),(5,13),(6,15),(7,18),(8,20),(9,22),(10,25),(12,30),(13,32),(14,35),(15,37),(16,39),(17,42),(18,44),(19,47),(20,49),(22,54),(23,56),(26,63)]
jobs=[(2,7),(3,9),(3,10),(4,11),(4,12),(5,14),(6,16),(8,21),(9,23),(13,33),(16,40),(22,55),(23,57),(26,64)];n1=int(sys.argv[1]);n2=int(sys.argv[2]);tim=float(sys.argv[3]);Rstar=76
for nm,gg in G0[n1:n2]:
 g=gen(gg);seenp=set();pv=[]
 for s in V:
  if s in seenp:continue
  O={point(s,h)for h in g};seenp.update(O);pv.append(s)
 foc=pv+[3];defs=[];M=[];ls=[];sz=[]
 for dn,w,U in D5:
  if w*len(g)*len(U)>Rstar*240:continue
  st=set(U)
  while st:
   ix=next(iter(st));O={tuple(ix[i]for i in v)for v in g};st-=O;ll=len(O)
   if w*ll>Rstar or ll>64:continue
   rows=np.array(sorted(O),np.int16);F=(CX[np.array(foc)]@rows[:,:6].T==dn).sum(axis=1);defs.append((dn,rows));M.append(F);ls.append(w*ll);sz.append(ll)
 M=np.array(M).T;ls=np.array(ls);sz=np.array(sz);print('GROUP',nm,len(g),len(pv),len(defs),flush=True)
 for k,r in jobs:
  budget=60*r-145*k
  for strict in [True,False]:
   fn=out/f'{"strict"if strict else "free"}-k{k}-m{r}.json'
   if fn.exists()or(not strict and(out/f'strict-k{k}-m{r}.json').exists()):continue
   allow=(ls+2*M[-1]<=budget)&(sz<=r)
   if strict:allow&=(M[-1]==0)
   if not np.any(allow):continue
   ii=np.flatnonzero(allow);C=M[:,ii];T=np.vstack((C[:-1],sz[ii],ls[ii]+2*C[-1]));lo=np.r_[[k]*len(pv),r,0];up=np.r_[[r]*len(pv),r,budget]
   f0=milp(np.zeros(len(ii)),integrality=np.ones(len(ii)),bounds=Bounds(0,r//sz[ii]),constraints=LinearConstraint(T,lo,up),options={'time_limit':tim})
   if f0.x is None:continue
   v=np.rint(f0.x).astype(int);R=[(dn,list(map(int,c)))for t,j in zip(v,ii)for _ in range(t)for dn,O in [defs[j]]for c in O];hh=[sum(sum(c[i]for i in range(6)if s>>i&1)==dn for dn,c in R)for s in range(64)];assert len(R)==r and hh[0]==0 and min(hh[s]for s in V)>=k and (not strict or hh[3]==0)
   fn.write_text(json.dumps(dict(k=k,m=r,actual_h=hh[3],group=nm,planes=R,hits=hh),separators=(',',':')));print('NATIVE',k,r,'strict?',strict,hh[3],nm,flush=True)
