"""Build exact Q(phi) height factors from ANY advertised rank-two-defect endpoint candidate, choosing component vertices versus native generators optimally. Avoid reporting a random scan as a lower bound."""
from original_twodef_width20_locus import h,geom,SS,canon,O,Q,div,neg,add,mul,sub,sign,sumq,keyq
from gamma_dd_census import A
from original_balanced_real import ref,ker
from original_four_nineteen_witness import encode
import sys,json
from collections import defaultdict
def go(d,b,ex):
 k='_'.join(map(str,d));raw=json.loads((h/f'original_double_{k}_basis.json').read_text());I=[j for j,r in raw];u=[[[tuple(map(Q,v))for v in row]for row in gs]for j,gs in raw];e,yy=geom(b,I,u);S=list(zip(*SS))
 ne={};K=[];G=defaultdict(set);edges=[]
 for i in range(len(I)):
  t=[]
  for a in (0,1):
   y=canon(yy[a][i]);u=(a,y)
   if u not in ne:ne[u]=len(K);K.append(y)
   t.append(ne[u])
  x,y=t;G[x].add(y);G[y].add(x);edges.append((x,y))
 Z=[S[j]for j in d];fixed={j:i for i,j in enumerate(d)};ad={};seen=set();comp=[]
 for i in range(len(K)):
  if i in seen:continue
  c={i};p=[i]
  for t in p:
   q=G[t]-c;c|=q;p.extend(q)
  seen|=c;es=[j for j,(x,y)in enumerate(edges)if x in c];comp.append([len(c),len(es)])
  if len(c)<=len(es):
   for j in sorted(c):ad[j]=len(Z);Z.append(K[j])
  else:
   for j in es:fixed[I[j]]=len(Z);Z.append(S[I[j]])
 assert len(Z)==ex;F=[[O]*30 for j in Z];one=(Q(1),Q(0))
 for j,i in fixed.items():F[i][j]=one
 for i,j in enumerate(I):
  if j in fixed:continue
  x,y=(row[i]for row in yy);v=next(t for t,s in enumerate(S[j])if s!=O);D=div(add(x[v],y[v]),S[j][v]);v1,v2=edges[i];F[ad[v1]][j]=div(next(t for t in x if t!=O),D);F[ad[v2]][j]=div(next(t for t in y if t!=O),D)
 assert all(sign(t)>=0 for r in Z+F for t in r)and all(sumq(mul(r[i],F[a][j])for a,r in enumerate(Z))==s for i,row in enumerate(SS)for j,s in enumerate(row))
 ix=ref(Z)[0];assert len(ix)==len(ref(Z+S)[0])==5 and len(ref(S)[0])==4;af=ker([[r[i]for i in ix]for r in S]);assert len(af)==1;sg=[sign(sumq(mul(r[i],x)for i,x in zip(ix,af[0])))for r in Z];D2=[j for j,v in enumerate(A)if any(sumq(mul((Q(x),Q(0)),y)for x,y in zip(v,z))!=O for z in Z)];assert D2==list(d)
 sm=[sum(1<<i for i,a in enumerate(r)if a!=O)for r in Z];xt=sum(all(z&~s for j,z in enumerate(sm)if i!=j)for i,s in enumerate(sm));print('physical model size',len(Z),'rank 5, extreme individually orthant exposed',xt,'true defects',D2,'transverse counts',(sg.count(-1),sg.count(0),sg.count(1)),'components',comp,flush=True)
 out=dict(defect=list(d),source_columns=[encode(z)for z in Z],target_coefficients=[encode(f)for f in F],generator_sides=sg,rank_rows=ix)
 fn=h/f'original_{ex}_vertices_witness.json';fn.write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('PASS exact positive golden native factor and true physical four-section at or below',ex,'affine model, actual transverse split above; sum-normalization constant',flush=True);return out
if __name__=='__main__':
 d=tuple(map(int,sys.argv[1].split('_')));w=int(sys.argv[2]);a=list(map(Q,sys.argv[3:]));go(d,tuple(zip(a[::2],a[1::2])),w)
