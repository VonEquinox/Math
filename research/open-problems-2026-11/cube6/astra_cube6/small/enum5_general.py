"""Five-dimensional maximal 14-plane almost-6-covers. Repetitions allowed."""
from pathlib import Path
import itertools as it, numpy as np, time,json,sys,math,os
from collections import Counter
from scipy.optimize import linprog
p=Path(os.environ.get("CUBE_OUT",Path(__file__).resolve().parent))
LPW=set()
def from_orig():
 dc=set()
 fpath=os.environ.get('CUBE5_TABLE') or (Path(__file__).resolve().parent.parents[1]/'astra_clifton4/real_orbits5.tsv')
 for line in Path(fpath).open():
  d,*nums,m=map(int,line.split())
  for a in set(it.permutations(nums)):
   dc.add(sum(1<<(x-1) for x in range(1,32) if sum(a[i] for i in range(5) if x>>i&1)==d))
 return sorted(dc)
R=from_orig();assert len(R)==2629
N=6;K=int(sys.argv[1]);planes=int(sys.argv[2])
V=range(1,32);non=sorted(h for h in R if h.bit_count()<16);T=np.array(non,dtype=np.int64)
A=np.array([[(int(h)>>(v-1))&1 for v in V] for h in T],dtype=np.int64); assert len(T)==2614
ee=list(it.combinations(range(6),2));cuts=[sum(1<<(v-1) for v in V if ((v>>i)^(v>>j))&1) for i,j in ee]
eMasks=[(1<<i)|(1<<j) for i,j in ee]
def parts():
 Q=[]
 def go(A,i):
  if i==6:
   if not (2<=len(A)<=5):return
   # known f(1,6)=6, f(2,6)=9, f(3,6)=11, f(4,6)=13.
   allowed=planes-{2:K,3:(3*K+1)//2,4:(11*K+5)//6,5:(25*K+11)//12}[len(A)];ei=sum(1<<j for j,s in enumerate(eMasks) if any((a&s)==s for a in A))
   xy=sum(1<<(x-1) for x in V if all(x&a==a or x&a==0 for a in A))
   Q.append((allowed,ei,xy));return
  for j in range(len(A)):go(A[:j]+[A[j]|1<<i]+A[j+1:],i+1)
  go(A+[1<<i],i+1)
 go([1],1);return Q
partsall=parts()
def graphreps():
 trans=[[1<<ee.index(tuple(sorted((s[i],s[j])))) for i,j in ee] for s in it.permutations(range(6))]
 seen=set();ans=[]
 for m in range(1,1<<15):
  # total point count forces ≥5 cuts. Duplicates impossible by contraction.
  if m in seen or not 5<=m.bit_count()<=14:continue
  ids=[j for j in range(15) if m>>j&1]
  seen.update(sum(z[i] for i in ids) for z in trans)
  if any((m&ei).bit_count()>al for al,ei,xy in partsall):continue
  ans.append((m,ids))
 return sorted(ans,key=lambda v:(len(v[1]),v[1]))
def enum(g):
 mult,idx=g;b0=planes-len(idx)
 want=np.array([max(0,K-sum((cuts[i]>>(v-1))&1 for i in idx)) for v in V],dtype=np.int64)
 permit=np.ones(len(T),dtype=bool)
 for al,ei,xy in partsall:
  if sum(mult[j] for j in range(15) if ei>>j&1)==al:permit&=(T&xy)!=0
 solutions=[];nodes=0; leaves=Counter()
 def dfs(J,d,b,sel):
  nonlocal nodes;nodes+=1;active=np.where(d>0)[0]
  if not len(active):
   if b:raise AssertionError('f(5,6)>=14')
   solutions.append(tuple(sorted(sel)));return
  if b<max(d) or not len(J):return
  for h in range(6):
   if not len(J):return
   ar=A[np.ix_(J,active)];dd=d[active];cnt=ar.sum(0)
   if not min(cnt):return
   if b==1:
    solutions.extend(tuple(sorted(sel+[int(T[j])])) for j in J[np.all(ar==1,1)]);return
   # Direct exact integer inequalities. LP supplies proposal only.
   ws=[np.ones_like(dd),dd]
   changed=False
   for y in ws:
    w=ar@y;C=int(w.max());rhs=int(dd@y)
    if rhs>b*C:return
    keep=w>=rhs-(b-1)*C
    if not keep.all():J=J[keep];changed=True;break
   if changed:continue
   if len(J)<35:break
   res=linprog(-dd,A_ub=ar,b_ub=np.ones(len(J)),bounds=(0,1));assert res.success
   y=np.maximum(np.rint(res.x*100000).astype('int64'),0);assert int(np.max(y))<=100001 and int(np.max(y))*31*max(K,b)<2**63;vf=np.zeros(31,dtype='int64');vf[active]=y;LPW.add(tuple(map(int,vf)));w=ar@y;C=int(w.max());rhs=int(dd@y)
   if rhs>b*C:return
   keep=w>=rhs-(b-1)*C
   if keep.all():break
   J=J[keep]
  if not len(J):return
  ar=A[np.ix_(J,active)];cnt=ar.sum(0)
  if not min(cnt):return
  v=active[np.argmin(cnt/d[active])];hits=J[A[J,v]>0];hits=sorted(hits,key=lambda j:(-int(A[j]@d),int(j)))
  avail=np.ones(len(T),bool)
  for y in hits:
   dfs(J[avail[J]],np.maximum(d-A[y],0),b-1,sel+[int(T[y])]);avail[y]=False
 dfs(np.flatnonzero(permit),want,b0,[])
 assert len(solutions)==len(set(solutions))
 return solutions,nodes
if __name__=='__main__':
 gr=[]
 for ln in (p/f'mg-{K}-{planes}.txt').open():
  ind,ct,*num=map(int,ln.split());assert len(num)==15 and sum(num)==ct and len(gr)==ind
  gr.append((num,[j for j,z in enumerate(num) for _ in range(z)]))
 print('graphs',len(gr),Counter(len(y) for x,y in gr),flush=True);out=(p/f'five_{K}_{planes}');out.mkdir(exist_ok=True)
 ids=set(map(int,sys.argv[3:])) if len(sys.argv)>3 else range(len(gr))

 for i,g in enumerate(gr):
  if i not in ids or (out/f"g{i}.json").exists():continue
  t=time.monotonic();s,n=enum(g);print(i,len(g[1]),len(s),n,round(time.monotonic()-t,3),flush=True)
  (out/f'g{i}.json').write_text(json.dumps({'cuts':[ee[j] for j in g[1]],'solutions':s,'nodes':n}))

 if LPW:(out/"weights.txt").write_text("".join(" ".join(map(str,vec))+"\n" for vec in sorted(LPW)))
