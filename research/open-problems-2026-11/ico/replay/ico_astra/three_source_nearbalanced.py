"""Classify the true homogeneous balance subspace after forgetting <=3 native stars. Probe ALL possible row-contact flats via modular rank upper bounds (never reduce arbitrary unknown reals); outputs only certified obstructions unless all joint slope/ordering tests are supplied."""
from original_balanced_real import prep,ker,ref,O
from original16_exact_finish import group
from itertools import combinations
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json,sys
h=Path(__file__).resolve().parent
def data():
 S,B,H=prep(30);A=[];I=[[i for i in range(32)if S[i][j]==O]for j in range(30)]
 for l in I:
  w=ker(list(zip(*[S[i]for i in l])));assert len(w)==1;r=[O]*32
  for i,x in zip(l,w[0]):r[i]=x
  A.append(r)
 piv=ref(S)[0];P=[[r[i]for i in piv]for r in S];return A,I,P
def modmat(M,p,phi):
 rr=lambda t:t.numerator*pow(t.denominator,-1,p)%p;return [tuple((rr(a)+phi*rr(b))%p for a,b in v)for v in M]
def rref(w,p,limit):
 d={}
 for v in w:
  v=list(v)
  for i,b in sorted(d.items()):
   if v[i]:
    t=v[i];v=[(x-t*y)%p for x,y in zip(v,b)]
  j=next((j for j,t in enumerate(v)if t),None)
  if j is None:continue
  z=pow(v[j],-1,p);v=[t*z%p for t in v]
  for i,b in d.items():
   if b[j]:
    t=b[j];d[i]=[(x-t*y)%p for x,y in zip(b,v)]
  d[j]=v
  if len(d)==limit:return None
 return tuple(tuple(d[k])for k in sorted(d))
def basis(A,P,D):
 K=list(zip(*ker([v for j,v in enumerate(A)if j not in D])));p=ref([list(x)+list(y)for x,y in zip(P,K)])[0];assert p[:4]==list(range(4));return [list(x)+[y[k-4]for k in p[4:]]for x,y in zip(P,K)]
def probe(R,S,D,p=251,phi=118):
 Q=modmat(R,p,phi);n=len(R[0]);Y=[j for j in range(30)if j not in D];star=[rref([Q[i]for i in S[j]],p,n)for j in range(30)];Z={};stack=[()];seen={()}
 while stack:
  B=stack.pop();a=0
  for j in Y:
   T=rref(B+star[j],p,n)
   if T==B:a|=1<<j
   elif T is not None and T not in seen:seen.add(T);stack.append(T)
  if a.bit_count()>=2:Z[a]=B
 maxs=sorted(Z,key=int.bit_count,reverse=True);maximal=[]
 for m in maxs:
  if all(m&~n for n in maximal):maximal.append(m)
 need=sum(1<<j for j in Y);covers=[(a,b,c)for a,b,c in combinations(maximal,3)if a|b|c==need]
 print('D',D,'actual height dimension',n,'single source maximal covers sizes',Counter(map(int.bit_count,maximal)),'all possible 3-row maximal-block covers',len(covers),flush=True)
 return Z,maximal,covers
def cases(k):
 G=group();xs=set(combinations(range(30),k));t=[]
 while xs:
  m=min(xs);o={tuple(sorted(g[i]for i in m))for g in G};assert o<=xs;xs-=o;t.append((m,len(o)))
 return t
def run(k):
 A,S,P=data();D0=basis(A,P,());H=Counter();eq=[];un=[]
 for D,sz in cases(k):
  Q=basis(A,P,D);H[len(Q[0])]+=sz
  if len(Q[0])==len(D0[0]):eq.append((D,sz))
  else:un.append((D,sz,Q))
 print('omitted',k,'exact dimension counts',H,'unbalanced reps',[(D,m,len(q[0]))for D,m,q in un],flush=True)
 for D,m,Q in un:probe(Q,S,D)
if __name__=='__main__':run(int(sys.argv[1]))
