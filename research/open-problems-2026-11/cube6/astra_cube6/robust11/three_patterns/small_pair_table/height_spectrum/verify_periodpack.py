"""Cold verifier without solver. The 39 cyclic blocks are rediscovered by class composition in the original Boolean cube, not the discovery MITM-3/4."""
from itertools import combinations,combinations_with_replacement as cw,permutations,product
from collections import defaultdict,Counter
from pathlib import Path
import json
p=Path(__file__).resolve().parent
C=[]
def w(rem,pre):
 if len(pre)==6:C.append(tuple(1-z for z in pre+[rem]));return
 for i in range(rem+1):w(rem-i,pre+[i])
w(5,[]);idx={c:i for i,c in enumerate(C)};seen=set();O=[];groups=defaultdict(list);V=[v for v in range(1,128)if v.bit_count()<=3];P=[];sm=set();S0=lambda m:((m<<1)&127)|(m>>6)
for v in V:
 if v in sm:continue
 P.append(v);m=v
 for _ in range(7):sm.add(m);m=S0(m)
assert len(P)==9 and len(V)==63
def hit(c,s):return int(sum(x for i,x in enumerate(c)if(s>>i)&1)==1)
for i,c in enumerate(C):
 if i in seen:continue
 fix=len(O);o=tuple(idx[c[j:]+c[:j]]for j in range(7));assert len(set(o))==7;O.append(o);seen.update(o);groups[tuple(sorted((1-x for x in c if x!=1),reverse=True))].append(fix)
FF=[tuple(sum(hit(C[j],v)for j in o)for v in P)for o in O]
cats=sorted(groups,reverse=True);S=[sum(hit(C[O[groups[t][0]][0]],v)for v in V if v.bit_count()==1)for t in cats];D=[sum(hit(C[O[groups[t][0]][0]],v)for v in V if v.bit_count()==2)for t in cats];shapes=[]
for bag in cw(range(7),7):
 if sum(S[i]for i in bag)==20 and sum(D[i]for i in bag)==60:shapes.append(tuple(bag.count(i)for i in range(7)))
assert len(shapes)==4
def partial(fam):
 if not fam:return [((),(0,)*9)]
 prev=partial(fam[1:]);t,k=fam[0];out=[]
 for z in cw(groups[t],k):
  zc=tuple(sum(FF[i][v]for i in z)for v in range(9))
  for g,h in prev:out.append((z+g,tuple(a+b for a,b in zip(zc,h))))
 return out
B=[]
for mult in shapes:
 fam=[(t,k)for t,k in zip(cats,mult)if k];from math import comb
 fam.sort(key=lambda v:-comb(len(groups[v[0]])+v[1]-1,v[1]));left=partial([fam[0]]);right=partial(fam[1:]);I=defaultdict(list)
 for e,m in left:I[m].append(e)
 for e,m in right:
  for v in I.get(tuple(20-y for y in m),()):B.append(tuple(sorted(i for k in (e+v)for i in O[k])))
assert len(set(B))==len(B)==39
ep=json.loads((p.parents[1]/'positive_real_spectrum/free-k20-m49.json').read_text());other=tuple(idx[tuple(c)]for z,c in ep['planes']if z==1);assert len(other)==49
perm=[a+b for a in permutations(range(2))for b in permutations(range(2,7))]
seq=lambda a,g:tuple(sorted(idx[tuple(C[i][j]for j in g)]for i in a))
Q={i:tuple(idx[tuple(C[i][j]for j in g)]for g in perm)for i in range(462)}
def canon(a):return min(tuple(sorted(Q[i][k]for i in a))for k in range(240))
cases=set()
for deck in B+[other]:
 assert all(sum(hit(C[i],v)for i in deck)==20 for v in V)
 for a,b in (list(combinations(range(7),2))if deck==other else [(0,1),(0,2),(0,3)]):
  g=(a,b,*(i for i in range(7)if i not in(a,b)));cases.add(canon(seq(deck,g)))
frozen=[tuple(d)for d in json.loads((p/'period49-native-sources.json').read_text())];assert len(cases)==len(frozen)==25 and set(frozen)==cases
forest=json.loads((p/'packing49-forest-free.json').read_text());assert len(forest)==len(frozen);cnt=Counter();scale=10**7;cap=[20 if s==3 else 7 for s in range(1,64)]
for deck,tree in zip(frozen,forest):
 cc=Counter(deck);ix=sorted(cc);C0=[[hit(C[j],s)for j in ix]for s in range(1,64)]
 def f(lo,up,t):
  op=t[0];cnt[op]+=1
  if op=='raw':
   assert sum(lo)>17 or sum(up)<17 or any(sum(i*j for i,j in zip(v,lo))>w for v,w in zip(C0,cap)) or (sum(up)==17 and any(sum(i*j for i,j in zip(v,up))>w for v,w in zip(C0,cap)));return
  if op=='split':
   _,j,k,l,r=t;assert lo[j]<=k<up[j];u=up.copy();u[j]=k;b=lo.copy();b[j]=k+1;f(lo,u,l);f(b,up,r);return
  assert op in ['tight','dual'];y=[0]*63
  for i,h in t[1]:assert 0<=i<63 and h>0 and type(h)==int and y[i]==0;y[i]=h
  z=[scale-sum(h*row[j]for h,row in zip(y,C0))for j in range(len(ix))];g=sum(i*j for i,j in zip(y,cap))+sum(r*(b if r>0 else a)for r,a,b in zip(z,lo,up))-17*scale
  if op=='dual':assert g<0;return
  assert g>=0;dl=[max(a,b-g//r)if r>0 else a for a,b,r in zip(lo,up,z)];du=[min(b,a+g//-r)if r<0 else b for a,b,r in zip(lo,up,z)];assert dl!=lo or du!=up;f(dl,du,t[2])
 f([0]*len(ix),[cc[j]for j in ix],tree)
print('PASS from scratch 4 true seven-orbit class multisets, 39 C7 individual 20/49 covers, 25 marked cover orbits after including independent AD5 source; all 25 real-deck restrictions infeasible even when hole fully ignored.',dict(cnt),'total',sum(cnt.values()))
