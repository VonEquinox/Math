"""True necessary nested slack for *every* balanced 20-generator original section at an extremal slope. Only fixed shared endpoints and actual native points as columns; all true facets of canonical mother valid as all mobile singletons lie on segments of their native and canonical endpoints."""
from original_balanced_real import data0,ref,ker
from original_balanced_low_endpoint import h,canon
from polar_threelevel_pencils import Q,O,mul,div,sub,add,sumq,keyq,sign,neg
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys,json,os,subprocess
def dot(x,y):return sumq(mul(a,b)for a,b in zip(x,y)if a!=O and b!=O)
def slots(b,S,G):
 V=[];at=[{},{}];E=[]
 for j,gg in enumerate(G):
  v=[dot(b,r)for r in zip(*gg)];a=[div(t,s[j])for t,s in zip(v,S)if s[j]!=O];lo=min(a,key=keyq);hi=max(a,key=keyq);D=sub(hi,lo);assert sign(D)>0
  pair=[tuple(sub(t,mul(lo,s[j]))for t,s in zip(v,S)),tuple(sub(mul(hi,s[j]),t)for t,s in zip(v,S))];e=[]
  for z,p in enumerate(pair):
   assert all(sign(x)>=0 for x in p);u=canon(p)
   if u not in at[z]:at[z][u]=len(V);V.append(u)
   e.append(at[z][u])
  E.append(tuple(e))
 assert len(V)==20 and len(set(E))==30 and [len(d)for d in at]==[10,10];return V,E
def orbit(Vs):
 from original16_exact_finish import group
 S,G=data0();fmap={tuple(i for i,x in enumerate(s)if x==O):k for k,s in enumerate(S)}
 def norm(r):return tuple(div(q,next(x for x in r if x!=O))for q in r)
 # Physical facets may be normalized differently; obtain row scaling from each row's positive native maximum.
 w=[max(r,key=keyq)for r in S];V0=[set(norm(tuple(div(a,t)for a,t in zip(v,w)))for v in X)for X in Vs]; seen=set()
 for g in group():
  fp=[fmap[tuple(sorted(g[i]for i in ix))]for ix in fmap];v=set(norm(tuple(r[k]for k in fp))for r in V0[0]);seen.update(i for i,r in enumerate(V0)if v==r)
 print('PASS canonical full20 endpoints geometric H3 orbit indices',sorted(seen),flush=True);assert len(seen)==len(V0)==10
def build():
 S,G=data0();bs=[tuple(zip(x[::2],x[1::2]))for l in(h/'original_balanced_le22.dat').read_text().splitlines()if l.startswith('20 ')for x in [list(map(Q,l.split()[1:]))]];VE=[slots(b,S,G)for b in bs];orbit([v for v,_ in VE]);V,E=VE[0];X=list(zip(*S));d=Counter(i for e in E for i in e);L={i for i in d if d[i]==1};C=set(d)-L;nat={j for j,e in enumerate(E)if set(e)&L};assert len(C)==14 and len(nat)==6 and all(not set(e)<=L for e in E)
 # The two-core has minimum two, is connected, and has strictly positive cycle excess; any removed group containing core vertices touches more native edges than the removed budget. A leaf can move towards its adjacent native ray, not an arbitrary factor.
 deg=Counter(i for e in E if not(set(e)&L)for i in e);assert min(deg.values())>=2 and len(deg)==14;adj={i:{v for e in E if i in e and not(set(e)&L)for v in e if v!=i}for i in C};t=[min(C)];seen=set(t)
 for i in t:
  for k in adj[i]-seen:t.append(k);seen.add(k)
 assert seen==C and len(E)-len(L)>len(C)
 ix=ref(V)[0];assert len(ix)==5;U=[[r[i]for i in ix]for r in V];fixed=sorted(C);Z=[V[i]for i in fixed]+[X[j]for j in sorted(nat)];rows={}
 for ix0 in combinations(range(len(U)),4):
  K=ker([U[i]for i in ix0])
  if len(K)!=1:continue
  f=K[0];s=[dot(f,v)for v in U];sg={sign(x)for x in s}
  if -1 in sg and 1 in sg:continue
  if -1 in sg:f=list(map(neg,f));s=list(map(neg,s))
  v=next(x for x in s if x!=O);f=tuple(div(a,v)for a in f);z=sum(1<<i for i,x in enumerate(s)if x==O);assert z not in rows or rows[z]==f;rows[z]=f
 M=[[dot(f,[r[i]for i in ix])for r in Z]for _,f in sorted(rows.items())];assert all(sign(x)>=0 for r in M for x in r);en=lambda r:[[str(a),str(b)]for a,b in r]
 (h/'balanced20_pinned_nested.json').write_text(json.dumps({'S':[en(r)for r in M],'mother_facets':len(rows),'fixed':fixed,'native':sorted(nat)},separators=(',',':'))+'\n');print('PASS rank-five 20-point canonical mother all actual facets',len(rows),'intrinsically mandatory fourteen shared endpoint atoms and six native points, sparse nested slack',len(M),len(M[0]),flush=True);return M
def main():
 M=build()
 if '--test'in sys.argv:
  import polar_b17_last_joint as hp;hp.get=lambda n:M;hp.run(1,120,False,0,0,'balanced20_pinned_nested')
if __name__=='__main__':main()
