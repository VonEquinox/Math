"""Classify possible extra physical fifth-rank heights with respect to the 15-ray 3+3 hull, via Q(phi) facet incidences. In case the unique degree-two endpoint is dropped, ALL 16 labels must serve targets, so each lies in the original canonical 15-ray cone by the complete target-face line description. This permits using all 31 intrinsic facets, unlike an arbitrary 16th vertex."""
from polar_w16_targets import *
from gale_full_vertex_space import ker,ref
from itertools import combinations
from collections import Counter
def cv(a,b):return sumq(mul(x,y)for x,y in zip(a,b))
def raybasis(V):
 ij=ref(V)[0];assert len(ij)==5;return ij,[[u[j]for j in ij]for u in V]
def cov(X,b):
 ir=ref(list(map(list,zip(*X))))[0];rr,ss=ref([X[i]+[b[i]]for i in ir]);assert rr==list(range(5));v=[r[-1]for r in ss];assert all(cv(u,v)==q for u,q in zip(X,b));return v
def inputd():
 d=json.loads((h/'polar_cutgraph_3.json').read_text());H=[[tuple(map(Q,v))for v in r]for r in d['heights']];i=d['omitted'][0].bit_length()-1;J=[k for k,v in enumerate(d['edges'])if i in v];assert len(J)==2
 ij,X=raybasis(H);B=fac(H);F=[cov(X,b)for b in B];Pt=[[r[j]for r in SS]for j in J];cX=[[y[k]for k in ij]for y in Pt]
 R=[cov(X,list(q))for q in zip(*H)];assert all(all(sign(cv(p,r))>=0 for p in cX+X)for r in R);return i,J,ij,X,B,F,cX,R
def main():
 i,J,ij,X,B,F,cX,R=inputd();cm=[{j for j,x in enumerate(r)if x==O}for r in B];ro=[{j for j,x in enumerate(r)if x==O}for r in zip(*[[cv(p,v)for v in R]for p in X])];print('facets',len(F),'physical coordinate facets',sum(c in ro for c in cm),'unrepresented',[(u,len(c))for u,c in enumerate(cm)if c not in ro],flush=True)
 def nrm(z):
  w=next(v for v in z if v!=O);return tuple(div(v,w)for v in z)
 allr={};ix=0
 for tt in combinations(range(len(R)),4):
  q=ker([R[a]for a in tt]);ix+=1
  if len(q)!=1:continue
  v=q[0];sg={sign(cv(v,r))for r in R}
  if 1 in sg and -1 in sg:continue
  if -1 in sg:v=[neg(t)for t in v]
  ss=next(t for t in [cv(v,r)for r in R]if t!=O);v=tuple(div(t,ss)for t in v);k=nrm(v);allr[k]=v
 A=list(allr.values());vis=[sum(1<<j for j,f in enumerate(F)if sign(cv(v,f))<0)for v in A];print('ambient rays',len(A),'vis histogram',dict(Counter(map(int.bit_count,vis))),'union facets ever violated',set(j for m in vis for j in range(len(F))if m>>j&1),flush=True)
 small=sum(1<<j for j in range(len(F))if any(v>>j&1 for v in vis));(h/'polar_w16_facet_vis.json').write_text(json.dumps({'omitted':i,'J':J,'negative':vis,'ever':small,'always':sum(1<<j for j in range(len(F))if not(small>>j&1))}));return
if __name__=='__main__':main()
