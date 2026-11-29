"""Classify and export genuine 19-point four-bodies found by direct grid geometry, especially models with >=8 native vertices. Dedup labelled source shores and all native H3 permutations exactly; does not identify merely equal counts. For each, separately lift each facet into the maximal valid interval, choose midpoint unless searching variants, and check all original slack entries."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import product,combinations
import json,sys
from original16_exact_finish import exact,P,E,O,sign,Q,mul,div,plus,minus,sub,neg,add,sumq,scale,group,Qkey
from original_small_extreme_setup import SS
from gamma_fast_verify import G
h=Path(__file__).resolve().parent;d=h/'original18_six_native'
def mulv(a,b):return sumq(map(mul,a,b))
def en(V):return [[[str(a),str(b)]for a,b in r]for r in V]
def num(V):return [[tuple(map(Q,z))for z in v]for v in V]
@lru_cache(None)
def cov():
 AV=[[mulv(l,p)for p in P]for l in E];M=[[i for i,q in enumerate(AV)if all((a==O)==(b==O)for a,b in zip(q,row))]for row in SS];assert all(len(v)==1 for v in M);Y=[]
 for s,(i,)in zip(SS,M):
  j=next(j for j,u in enumerate(s)if u!=O);k=div(s[j],AV[i][j]);assert sign(k)>0;Y.append(scale(k,E[i]))
 assert [[mulv(l,p)for p in P]for l in Y]==SS
 return Y
def make(M,steps,z):
 typ,X=exact(M,steps);assert typ=='YES';A,B=X;pa=len(A);qb=len(B);miss=sorted(set(range(30))-{z for r in M for z in r if z>=0});assert len(miss)==z
 lo0=max([neg(t[3])for t in A],key=Qkey);hi0=min([t[3]for t in B],key=Qkey);assert sign(sub(hi0,lo0))>0;v=(O,O,O,div(add(lo0,hi0),(2,0)));Y=[plus(t,v)for t in A]+[minus(t,v)for t in B];verts=[tuple(div(x,w[3])for x in w[:3])+(div((s,0),w[3]),)for w,s in zip(Y,[1]*pa+[-1]*qb)]+[P[j][:3]+(O,)for j in miss];assert len(verts)==18
 orig=[[O for j in range(30)] for i in range(18)];one=(Q(1),Q(0))
 for a,r in enumerate(M):
  for b,j in enumerate(r):
   if j<0:continue
   F=plus(A[a],B[b]);assert sign(F[3])>0 and F==scale(F[3],P[j]);alpha=div(one,F[3]);orig[a][j]=orig[pa+b][j]=alpha
 for jj,j in enumerate(miss):orig[pa+qb+jj][j]=one
 H=[];ranges=[];edges=0
 for l in cov():
  ax=[mulv(l,t)for t in A];bx=[mulv(l,t)for t in B];aa=max(list(map(neg,ax)),key=Qkey);bb=min(bx,key=Qkey);assert sign(sub(bb,aa))>=0;edges+=aa!=bb;mid=div(add(aa,bb),(Q(2),Q(0)));H.append([add(t,mid)for t in ax]+[sub(t,mid)for t in bx]+[mulv(l,P[j])for j in miss]);ranges.append((aa,bb))
 assert all(sign(x)>=0 for r in H for x in r)and [[sumq(mul(x,orig[k][j])for k,x in enumerate(r))for j in range(30)]for r in H]==SS
 return dict(split=[pa,z,qb],missing=miss,M=M,vertices=en(verts),H=en(H),V=en(orig),positive_interval_facets=edges,intervals=en(ranges))
def run():
 tab=[list(map(int,l.split()))for l in(d/'prog4.dat').open()];cat={r[5]:r for r in json.loads((d/'catalog.json').read_text())if r[4]==4};G0=group()
 @lru_cache(None)
 def ac(m):
  return tuple(sum(1<<g[j]for j in range(30)if m>>j&1)for g in G0)
 D={};ct=Counter();part=0
 for l in(d/'direct_yes4.dat').read_text().splitlines(keepends=True):
  if not l.endswith('\n'):continue
  j,p,q,*m=map(int,l.split());z,p0,q0,_,_,_,rr,cc=cat[j];assert len(m)==p*q and(rr,cc)==(p,q);ct[z]+=1
  if p+q!=p0+q0:part+=1;continue
  M=[m[i*q:(i+1)*q]for i in range(p)];R=[sum(1<<v for v in r if v>=0)for r in M];C=[sum(1<<v for v in r if v>=0)for r in zip(*M)];mis=((1<<30)-1)^sum(R);orb=ac(mis);best=min(orb);idx=[i for i,v in enumerate(orb)if v==best];key=min(tuple(sorted((tuple(sorted(ac(t)[i]for t in R)),tuple(sorted(ac(t)[i]for t in C)))))for i in idx);D.setdefault((best,key),(j,M,z))
 print('genuine exact leafs by #plane sources',ct,'partly placed remain',part,'ordered native selected-mask grids up to true source and H3 only',len(D),flush=True);out=h/'original18_six_witnesses';out.mkdir(exist_ok=True);W={};hist=Counter()
 for i,(key,(j,M,z))in enumerate(sorted(D.items())):
  _,_,_,n,*st=tab[j];obj=make(M,list(zip(st[::2],st[1::2])),z);hist[(tuple(obj['split']),obj['positive_interval_facets'])]+=1
  f=out/f'{i:04d}.json';f.write_text(json.dumps(obj,separators=(',',':'))+'\n');W[str(key)]=f.name
 (out/'catalog.json').write_text(json.dumps(W,separators=(',',':'))+'\n');print('PASS all presently stored actual 18-body witnesses have exact real source hulls with physical native section and all 960 native slack entries correct; all scalar height-flex dimensions',hist,flush=True)
if __name__=='__main__':run()
