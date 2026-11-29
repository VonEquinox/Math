"""Exact-checkable primal search only. Never use a time-limited floating infeasibility as a general NO."""
from pathlib import Path
from itertools import permutations,product,combinations
from collections import defaultdict,Counter
import numpy as np,sys,time,json
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
root=Path(__file__).resolve().parents[3];here=Path(__file__).resolve().parent;n=7;V=[s for s in range(1,128)if s.bit_count()<=3];inc=np.array([[(s>>i)&1 for i in range(7)]for s in V],int);weights=np.array([(10,2,1)[s.bit_count()-1]for s in V],int);shape=set()
for l in (root/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,m=map(int,l.split());shape.add((d,tuple(sorted(a+[2*d-sum(a)]))))
assert len(shape)==243
cells=[(1,6),(2,5),(3,4)];U=tuple(range(7))
def on(s,p):return sum(1<<p[i]for i in U if s>>i&1)
def group(gens):
 G={U};Q=[U]
 for a in Q:
  for h in gens:
   b=tuple(h[a[j]]for j in U)
   if b not in G:G.add(b);Q.append(b)
 return sorted(G)
def cyc(S):
 out=list(U)
 for j,x in enumerate(S):out[x]=S[(j+1)%len(S)]
 return tuple(out)
def sym(S):return [cyc([u,v])for u,v in zip(S,S[1:])]
def groups(t):
 A=U[:t];B=U[t:];out=[]
 for a in [['sym'],['cyc'],['one']]:
  gs=sym(A)if a==['sym']else[cyc(A)]if a==['cyc']else[]
  for name,g in [('sym',sym(B)),('cyc',[cyc(B)]),('dihedral',[cyc(B),tuple(reversed(B))] if not A else [cyc(B),tuple(U[:t])+tuple(reversed(B))]),('sym@5',sym(B[:5])),('cyc@5',[cyc(B[:5])]),('sym@4',sym(B[:4])),('cyc@4',[cyc(B[:4])]),('sym@3',sym(B[:3])),('cyc@3',[cyc(B[:3])]),('pairpair',[cyc(B[:2]),cyc(B[2:4])]),('parallel',[tuple((cyc(B[:2])[cyc(B[2:4])[j]])for j in U)]),('trans',[cyc(B[:2])])]:
   gg=group(gs+g);out.append((str(a[0])+name,gg))
 seen=set();return[(name,G)for name,G in out if tuple(G)not in seen and not seen.add(tuple(G))]
def allrows(t,pure):
 budget=3+11*(10,2,1)[t-1];out={}
 for d,s in shape:
  H=(inc@np.array(s)==d);w=int(weights@H)
  if 60-w>budget or (pure and w!=60):continue
  S=np.array(sorted(set(permutations(s))),int);Vv=inc@S.T==d;out[d,s]=(S,Vv,60-w)
 return out

def solve(t,G,name,pure,ro,secs):
 mark=(1<<t)-1;Y=np.array([0 if s==mark else 11 for s in V],int);target=Y.copy();c=[];w=[];cc=[];h=[];bud=3+11*(10,2,1)[t-1];offs=[];sweep=0
 used=set();rrows=[]
 for i,s in enumerate(V):
  if s in used:continue
  z={on(s,g)for g in G};used|=z;rrows.append(i)
 for (d,s),(S,H,loss)in ro.items():
  sm={tuple(a):k for k,a in enumerate(S.tolist())};alive=set(range(len(S)));Garr=np.array(G,dtype=int)
  while alive:
   j=min(alive);orb={sm[tuple(a)]for a in S[j][Garr].tolist()};alive-=orb
   if len(orb)>27 or loss*len(orb)>bud:continue
   ids=sorted(orb);c.append(len(ids));cc.append((d,[tuple(v)for v in S[ids].tolist()]));h.append(np.sum(H[rrows,:][:,ids],axis=1));w.append(loss*len(ids))
 if not c:return
 c=np.array(c,int);w=np.array(w,int);H=np.array(h,int).T;X=np.vstack([H,c,w]);ii=rrows.index(V.index(mark));L=np.r_[Y[rrows],27,0];Hi=np.r_[np.full(len(rrows),1e6),27,bud];Hi[ii]=6
 # Equality at the genuinely deficient vertex is essential; every other point at least 11.
 ans=milp(-H[ii].astype(float),bounds=Bounds(0,27//c),constraints=LinearConstraint(csc_matrix(X),L,Hi),integrality=np.ones(len(c)),options={'time_limit':secs,'mip_rel_gap':0.0});print('t',t,'group',name,len(G),'pure',pure,'row-orbits',len(rrows),'plane-orbits',len(c),'solver',ans.status,'primal',ans.x is not None,flush=True)
 if ans.x is not None:
  x=np.rint(ans.x).astype(int);assert (X@x>=L).all()and(X@x<=Hi).all();rows=[(d,a)for k,(d,orbs)in zip(x,cc)for j in range(k)for a in orbs];assert len(rows)==27;native=[sum(sum(c[i]for i in U if u>>i&1)==d for d,c in rows)for u in V];assert native[V.index(mark)]>=0 and all(v>=11 for u,v in zip(V,native)if u!=mark);res={'weak':mark,'row_source':'maximal real augmented coefficients whose sum is 2*d','rows':rows,'histogram':dict(Counter(native))};actual=native[V.index(mark)];fp=here/f'one-mark-{mark}-actual-{actual}.json';fp.write_text(json.dumps(res));print('TRUE CONCENTRATED only short marked point',mark,'coverage',actual,'file',fp.name,flush=True);return actual==6
 return False
if __name__=='__main__':
 t=int(sys.argv[1]);secs=float(sys.argv[2])if len(sys.argv)>2 else 3;gs=groups(t)
 for pure in [True,False]:
  ro=allrows(t,pure)
  for name,G in gs:
   if solve(t,G,name,pure,ro,secs):quit()
