"""Exact noncoplanar seven target completion by a possible eighth true shape,
including one moving triangular face. Drop endpoint coupling only for rejection."""
from replay_common import *
from fractions import Fraction
import json
FULL=(1<<30)-1
LOW=(1<<32)-1
R=[mask(i for i,a in enumerate(z)if a!=O)for z in S]
AP=[mask(i for i,z in enumerate(a)if z>0)for a in A]
AN=[mask(i for i,z in enumerate(a)if z<0)for a in A]
def trim(h,f):
 q=h^1
 while q!=h:
  q=h
  for j in bits(FULL^f):
   if not h&AP[j]:h&=~AN[j]
   if not h&AN[j]:h&=~AP[j]
 if any(not h&(AP[j]|AN[j])for j in bits(f)):return 0
 return h
def det(M):
 if len(M)==1:return M[0][0]
 return sumq(mul(a if i%2==0 else neg(a),det([r[:i]+r[i+1:]for r in M[1:]]))for i,a in enumerate(M[0])if a!=O)
def c3(X):
 return tuple(det([list(row[:i]+row[i+1:])for row in X]) if i%2==0 else neg(det([list(row[:i]+row[i+1:])for row in X]))for i in range(4))
J0=ref(list(zip(*V)))[0]
L=ref([[*(V[j]),*S[j]]for j in J0])[1];assert len(L)==4
back=list(zip(*(l[4:]for l in L)))
assert all(tuple(dot(row,V[j])for row in back)==S[j]for j in range(30))
norm=tuple(sumq(row[i]for row in back)for i in range(4))
def test_interval(aff,strict,n0):
 lo=hi=None
 los=his=False
 for a,b,s in zip(aff[0],aff[1],strict):
  c=sign(b)
  if not c:
   if sign(a)<0 or s and a==O:return None
   continue
  h=div(neg(a),b)
  if c>0:
   if lo is None or sign(sub(h,lo))>0:lo,los=h,s
   elif h==lo:los=los or s
  else:
   if hi is None or sign(sub(h,hi))<0:hi,his=h,s
   elif h==hi:his=his or s
 if lo is not None and hi is not None:
  v=sign(sub(lo,hi))
  if v>0 or v==0 and (los or his):return None
 if n0==1:assert lo is not None and hi is not None
 else:assert lo is hi is None
 return lo,hi
def form(f,J):
 K=list(bits(f));Y=ker([V[j]for j in K]);assert len(Y)==1
 z=Y[0];a=next(dot(z,V[j])for j in J if dot(z,V[j])!=O);z=scale(z,div(I,a))
 assert all(sign(dot(z,V[j]))>0 for j in J if not f>>j&1)
 return z
def conj(q,f,k,TF):
 J=list(bits(q));F=[a&FULL for a in TF];A0=[bool(a>>30)for a in TF]
 N=[form(a,J)if a.bit_count()>=3 else None for a in F];R0=[]
 for x in F:
  u=LOW
  for j in bits(q^x):u&=R[j]
  R0.append(trim(u,f))
 assert all(R0)
 H={i:tuple(dot(n,V[j])for j in J)for i,n in enumerate(N)if n is not None}
 if k!=24:return [(tuple(H.values()),R0,None,None)]
 constraints=[n for n,w in zip(N,A0)if w and n is not None]
 rest=[n for n,w in zip(N,A0)if not w and n is not None]
 cp,L0=ref([*[(*n,O)for n in constraints],(*norm,I)])
 if 4 in cp:return []
 free=[i for i in range(4)if i not in cp];assert len(free)<=1
 h0=[O if i not in cp else L0[cp.index(i)][-1]for i in range(4)]
 h1=[O]*4 if not free else [I if i==free[0]else neg(L0[cp.index(i)][free[0]])for i in range(4)]
 h0,h1=tuple(h0),tuple(h1)
 U0=[*back,*rest]
 Y0=[dot(u,h0)for u in U0];Y1=[dot(u,h1)for u in U0];Y2=[False]*32+[True]*len(rest)
 if not any(n is None for n in N):
  assert not free
  if test_interval((Y0,Y1),Y2,0) is None:return []
  return [(tuple(H.values()),R0,h0,None)]
 a=N.index(None);assert N.count(None)==1 and A0[a]
 b,c=list(bits(F[a]));P0=c3([V[b],V[c],h0]);P1=c3([V[b],V[c],h1]);out=[]
 for sig in (1,-1):
  all0=[mul((sig,0),dot(P0,V[j]))for j in J]
  all1=[mul((sig,0),dot(P1,V[j]))for j in J]
  it=test_interval((Y0+[u for j,u in zip(J,all0)if not F[a]>>j&1],Y1+[u for j,u in zip(J,all1)if not F[a]>>j&1]),Y2+[True]*5,int(bool(free)))
  if it is None:continue
  tt=[O]if not free else list(set(it))
  v=[tuple(sumq((x,mul(t,y)))for x,y in zip(all0,all1))for t in tt]
  v=[r for r in v if any(x!=O for x in r)]
  assert all(sign(u)>=0 for row in v for u in row)
  h=[H[i]for i in range(6)if i in H];d=[R0[i]for i in range(6)if i!=a]
  out.append((tuple(h+v),d+[R0[a]]*len(v),h0,(h1,it,all0,all1,a,F,R0)))
 return out
@lru_cache(None)
def conic(G,x):
 if not any(a!=O for a in x):return True
 for k in range(min(4,len(G)),0,-1):
  for b in combinations(G,k):
   p,W=ref([(*u,v)for u,v in zip(zip(*b),x)])
   if p==list(range(k))and all(sign(w[-1])>=0 for w in W[:k]):return True
 return False
C=Counter();live=[]
for line in (P/'t11_seven_survivor_small4.dat').open():
 q,f,k,*TF=map(int,line.split());C['profiles']+=1
 J=list(bits(q))
 Q=conj(q,f,k,TF)
 if not Q:C['no true physical extra']+=1;continue
 for idx,(G,D,h0,right)in enumerate(Q):
  fail=None
  for r in range(32):
   RR=tuple(w for h,w in zip(D,G)if h>>r&1)
   if not conic(RR,tuple(Smat[r][j]for j in J)):
    fail=r;break
  if fail is not None:C['exact slack coefficient cone fails']+=1;print('one true row impossible',q,f,k,idx,fail,flush=True);continue
  print('survives pointwise coefficient cones',q,f,k,idx,'moving',right is not None,flush=True)
  C['live']+=1
  live.append((q,f,k,tuple(TF),idx))
print('exact physical seven-point extension + one possible extra slack ray',dict(C),'remaining',live,flush=True)
(P/'t11_seven_physical_extra_candidates.json').write_text(json.dumps(live,separators=(',',':'))+'\n')
