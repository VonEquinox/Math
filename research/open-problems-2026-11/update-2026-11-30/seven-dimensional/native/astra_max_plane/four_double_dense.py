"""Small-shell exact all-real Fourier signatures for the 4D joint sharp frontier. An optimizer can propose bulk dense rows; each written positive certificate is verified in integers. No negative MIP is used as proof."""
from four_truecuts import *
from functools import cache
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
import json,os,sys
from math import ceil
beta=(0,5,4,3,2,3);dense=cut+six
A=np.array([[(h>>s)&1 for h in dense]for s in pts]+[[1]*len(dense),[h in cut for h in dense]],dtype=int);perms=list(__import__('itertools').permutations(range(5)))
P5=[tuple(min(y:=sum(1<<p[i]for i in range(5)if s>>i&1),31^y)for s in range(16)) for p in perms]
@cache
def rows(k,u):
 sm=[h for h in small if 6-h.bit_count()<=u and h];r0=6*np.ones(5,dtype=int);mats=[np.array(sg[s])for s in pts];out=[];orb=set();ap={h:tuple(sorted((sum(1<<p[s]for s in pts if h>>s&1))for p in P5))for h in sm}
 @cache
 def eh(n):
  D=defaultdict(list)
  for T in combinations_with_replacement(pts,n):
   ch=(sum((mats[s-1]for s in T),start=np.zeros(5,dtype=int))%6).tolist();D[tuple(ch)].append(T)
  return D
 def go(R,l,rest,fee):
  ww=k+sum((np.array(wt[h])for h in R),start=np.zeros(5,dtype=int))
  for T in eh(rest).get(tuple(ww%6),[]):
   K=(R,T)
   if K in orb:continue
   out.append(K)
   for p in P5:
    RR=tuple(sorted(sum(1<<p[s]for s in pts if h>>s&1) for h in R));TT=tuple(sorted(p[s] for s in T));orb.add((RR,TT))
  for j in range(l,len(sm)):
   h=sm[j];z=6-h.bit_count()
   if z<=rest:go(tuple(sorted(R+(h,))),j,rest-z,fee+z)
 go((),0,u,0);print('shell',k,u,'orbits',len(out),flush=True);return out
from collections import defaultdict
def solver(k,m,c,s0,e,sec):
 s=np.array([k+e.count(v)-sum(h>>v&1 for h in s0)for v in pts]+[m-len(s0),c],dtype=int);F=csc_matrix(A);res=milp(np.zeros(len(dense)),integrality=np.ones(len(dense)),bounds=Bounds(0,np.full(len(dense),m)),constraints=LinearConstraint(F,s,s),options={'time_limit':sec,'mip_rel_gap':0,'threads':1})
 if res.x is None:return
 x=np.rint(res.x).astype(int);assert np.array_equal(A@x,s)and min(x)>=0;C=Counter(s0)
 for v,h in zip(x,dense):
  if v:C[h]+=int(v)
 return C
def run(out,ks,sec):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 for k in ks:
  d=beta[k%6];lo=(25*k+11)//12;hi=(15*k+d)//6
  for m in range(lo,hi+2):
   c=max(0,(15*k+d-6*m+1)//2);f=out/f'k{k}-m{m}-c{c}.json'
   if f.exists():continue
   u=6*m+2*c-15*k;ok=0;n=0
   if u>5: # Here c=0 one above cutoff; first try superposition of any previously certified c=0 base + one actual noncut.
    uf=out/f'k{k}-m{m-1}-c0.json'
    if uf.exists():
     w=Counter({int(i):v for i,v in json.loads(uf.read_text()).items()});w[22]+=0;w[six[0]]+=1;f.write_text(json.dumps({str(i):v for i,v in w.items()if v},separators=(',',':')));continue
    print('wide',k,m,c,flush=True);continue
   for s0,e in rows(k%6,u):
    w0=np.array([k]*5)+sum((np.array(wt[h])for h in s0),start=np.zeros(5,dtype=int))-sum((np.array(sg[s])for s in e),start=np.zeros(5,dtype=int));assert np.all(w0%6==0);z=m-len(s0)-c-sum(w0//6)
    if z<0 or z%2 or sum(np.maximum(-(w0//6),0))>z//2:continue
    n+=1;W=solver(k,m,c,s0,e,sec)
    if W:f.write_text(json.dumps(W,separators=(',',':')));ok=1;break
   print('case',k,m,c,ok,'trials',n,flush=True)
if __name__=='__main__':run(sys.argv[1],map(int,sys.argv[3:]),float(sys.argv[2]))
