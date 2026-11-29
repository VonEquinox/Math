"""Independent rational reconstruction of K6 shared-height contradictions in real original nine-axis N=38 registry branches, starting from their emitted exact candidate target domains. Independently rebuild the proposed signed cut(s) and how to annihilate other carrier normals using only raw 11-slot signs; verify an individual modulus never needed. Additional full searches verify the complete true-mark state, not the unrestricted source."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import json,re,sys
P=Path(__file__).resolve().parent;D=P/'ten_nine';T=P/'nine_true_top';E=json.load((D/'k6Native.json').open())['edge']
def solve(eq,gr):
 pos=[i for i in range(20)if gr>>i&1];A=[[F(1 if p>>i&1 else -1)if b>>i&1 else F(0)for i in pos]for b,p in eq];pv=[];k=0
 for j in range(len(pos)):
  p=next((q for q in range(k,len(A))if A[q][j]),None)
  if p is None:continue
  A[k],A[p]=A[p],A[k];z=A[k][j];A[k]=[a/z for a in A[k]]
  for q in range(len(A)):
   if q!=k:
    w=A[q][j];A[q]=[a-w*b for a,b in zip(A[q],A[k])]
  pv.append(j);k+=1
 return {pos[j]for a,j in enumerate(pv)if all(z==0 for t,z in enumerate(A[a])if t!=j)}
def calc(i,f):
 x=next(t[4:]for t in json.load((T/'run38.json').open())if t[0]==i);w=x[0].split();n=int(w[1]);C=list(map(int,w[2:2+n]));R=list(map(int,x[-2].split()));V,r=R[:11],R[11:];sides=list(map(int,x[-1].split()));M=[j for j in range(38)if f>>j&1];L=[];N=[]
 for j in M:
  c=C[j];assert c.bit_count()==3;pa=sum(1<<z for z in {V[t]for t in range(11)if c>>t&1});L.append(sum(1<<a for a in range(11)if r[pa|1<<V[a]]==2));N.append([0 if L[-1]>>a&1 else 1 if sides[j]>>a&1 else -1 for a in range(11)])
 trace=next(l for l in(D/f'K6z{i}_{f}.trace').open()if l.startswith('K6 cut'));z=re.fullmatch(r'K6 cut real co-amplitude FAIL xs38_\d+_\d+ carrierMask (\d+) equations ([\d:,]+) candidateDomains ([\d:,]+) real labels ([\d:,]+)\n',trace);assert z;gr=int(z[1]);get=lambda u:[tuple(map(int,s.split(':')))for s in u.strip(',').split(',')if s];record=set(get(z[2]));dom=dict(get(z[3]));ass=dict(get(z[4]));assert set(dom)==set(M)and all(dom[t]==1<<j for t,j in ass.items());gp=[j for j in M if gr>>j&1];assert len({L[M.index(j)]for j in gp})==1
 space=[]
 for j,q in enumerate(L):
  if M[j]in gp:continue
  space.append(('generic on plane '+str(M[j]),sum(1<<M[t]for t,u in enumerate(L)if u==q)))
 for a,b in combinations(range(len(M)),2):
  if L[a]==L[b]:continue
  zero=0;non=0
  for l in range(len(M)):
   vals=[]
   for u,v in combinations([s for s in range(11)if L[l]>>s&1],2):
    if V[u]==V[v]:continue
    p=N[a][u]*N[b][v];q=N[a][v]*N[b][u]
    if p==q==0:vals.append(0)
    elif p!=q:vals.append(1)
   assert len(set(vals))<=1
   if vals:
    if vals[0]:non|=1<<M[l]
    else:zero|=1<<M[l]
  if non&gr:space.append((f'planes {M[a]},{M[b]}',zero))
 space.append(('generic full space',0));evidence={}
 for b in range(1,32):
  cr=[int(b>>u&1)-int(b>>v&1)for u,v in E];opts={j:{cr[t]for t in range(30)if dom[j]>>t&1}for j in M}
  if any(len(opts[j])!=1 for j in gp):continue
  u=sum(1<<j for j in gp if opts[j]!={0});pp=sum(1<<j for j in gp if opts[j]=={1});other=sum(1<<j for j in M if j not in gp and opts[j]!={0});sep=next((n for n,k in space if not(other&~k)),None)
  if u and sep is not None:evidence[u,min(pp,u^pp)]=(tuple(v for v in range(6)if b>>v&1),sep,pp)
 assert set(evidence)==record;K=sorted(record,key=lambda t:(t[0].bit_count(),t));assert min(b.bit_count()for b,p in K)>=2 and solve(K,gr)
 for e in reversed(K.copy()):
  if solve([u for u in K if u!=e],gr):K.remove(e)
 forced=solve(K,gr);print('Registry',i,'exact failed-source mask',f,'entire numerical rank branch ends', (D/f'K6z{i}_{f}.log').read_text().split()[-1],'carrier source IDs',gp,'minimal cut equations',[(b,p,evidence[b,p])for b,p in K],'nonzero scales forced zero',sorted(forced),'chosen target native points',ass,flush=True);assert (D/f'K6z{i}_{f}.log').read_text().endswith(' NONE\n')
 if i==222:assert K==[(3072,0),(3072,1024)]and forced=={10,11};assert [ass[10],ass[11]]==[2,0]
 return K
if __name__=='__main__':calc(222,4091);calc(4514,2047);print('PASS all independent Q-valued cut/rank checks; honest partial assignment and target domains in the actual search, not a complete factor/converse.')
