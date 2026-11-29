"""Z=P°: 3 scalar stresses tying the twelve 2-dimensional local dependency blocks at its pentavalent vertices. Scout optional missing-block support catalogues; only an independent exact cone replay can turn a new catalogue into an exclusion."""
from gale_full_vertex_space import *
from positive_orbits import G,fs
from functools import lru_cache
from collections import Counter
def info():
 S=list(zip(*load(False)));m=30;B=[];A=[];I={}
 for j in range(32):
  J=[i for i in range(m)if S[i][j]==O];B.append(sum(1<<i for i in J));L=ker(list(zip(*[S[i]for i in J])))
  if L:I[j]=tuple(range(len(A),len(A)+len(L)))
  for h in L:
   t=[O]*m
   for i,x in zip(J,h):t[i]=x
   A.append(t)
 return S,A,B,I
def census():
 S,A,B,I=info();Z=list(zip(*ker(list(zip(*A)))));assert len(A)==24 and len(Z[0])==3 and len(I)==12
 assert all(len(zz)==2 and len(ref([Z[i]for i in zz])[0])==2 for zz in I.values())
 D=set(combinations(I,2));rep=[];ans=Counter()
 while D:
  d=min(D);o={tuple(sorted(g[j]for j in d))for g in G};assert o<=D;D-=o
  r=len(ref([Z[i]for j in d for i in I[j]])[0]);rep.append((d,len(o),r));ans[r]+=len(o)
 assert len(rep)==3 and ans=={2:6,3:60}
 print('PASS 24 local relations, joint rank 21, three-dimensional stress space. Omitting any one of the 12 pentavalent vertices leaves Γ° unchanged (its two-row stress block has exact rank 2). Omitting any antipodal pair increases Γ° dimension by 2; any other pair by 1. H3 reps, orbit, joint stress rank:',rep,flush=True)
 for d,n,r in rep:
  # Dual vertices are primal facet normals; opposed original facet sets normalize to polar antipodes.
  from reflection_search import F
  from construct_ico import neg
  from residual_screen import div
  h=[tuple(div(q,F[fs[j]][1])for q in F[fs[j]][0])for j in d];assert (r==2)==(h[1]==tuple(neg(y)for y in h[0]))
 return rep
def scout(D):
 S,A,B,I=info();k={j for t in D for j in I[t]};W=list(zip(*ker([u for j,u in enumerate(A)if j not in k])));H=np.asarray([[fl(x)for x in r]for r in W]);m=30;mask=(1<<m)-1;G0=[g for g in G if {g[j]for j in D}==set(D)]
 def gm(a,g):return sum(1<<g[32+t]for t in range(m)if a>>t&1)
 @lru_cache(None)
 def close(a):
  R=H[[i for i in range(m)if a>>i&1]];u,s,V=np.linalg.svd(R,full_matrices=True);K=V[sum(s>1e-8):].T
  return mask if not K.shape[1]else sum(1<<i for i,v in enumerate(np.max(np.abs(H@K),axis=1))if v<1.e-7)
 seen={0};todo=[0];Y=set();Z=[];extra=[]
 while todo:
  a=todo.pop()
  for b in B:
   if not(b&~a):continue
   h=close(a|b)
   if h==mask or h in seen:continue
   orb={gm(h,g)for g in G0};assert not(seen&orb);seen|=orb;todo.append(h);raw=mask^h;R=H[[i for i in range(m)if h>>i&1]];u,s,V=np.linalg.svd(R,full_matrices=True);L=H@V[sum(s>1e-8):].T;d=L.shape[1]
   opt=linprog(np.r_[np.zeros(d),-np.ones(m)],A_ub=np.c_[-L,np.eye(m)],b_ub=np.zeros(m),bounds=[(None,None)]*d+[(0,1)]*m,method='highs');r=raw
   if opt.success:
    tt=opt.x[d:];pr=sum(1<<i for i,x in enumerate(tt)if x>.5)
    if np.minimum(tt,1-tt).max()<1.e-6 and not(pr&~raw):r=pr
   local=set()
   for g in G0:
    hh=gm(h,g);rr=gm(r,g)
    if hh in local:continue
    local.add(hh);j=sum(1<<i for i,b in enumerate(B)if not(b&~hh));jc=sum(1<<i for i,b in enumerate(B)if not(b&rr));assert not(j&~jc);Z.append((mask^hh,j,rr,jc))
    if rr:Y.add((rr,jc))
 key='_'.join(map(str,D));(here/f'polar_partial_gamma_{key}.json').write_text(json.dumps({'all':Z,'positive':sorted(Y)},separators=(',',':'))+'\n')
 print('P° missing pentavalent',D,'field dimension',len(W[0]),'candidate-closing flats',len(Z),'intrinsic nonnegative rectangles',len(Y),flush=True)
if __name__=='__main__':
 a=census()
 if len(sys.argv)>1:
  for d,s,r in a:
   if sys.argv[1]=='all' or d==tuple(map(int,sys.argv[1:])):scout(d)
