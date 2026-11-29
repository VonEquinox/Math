"""Smaller exact affine hulls of the bounded common-height capacity boxes, via universal equalities proved by rational LP duals. Fixed slope sections have no native common vertex outside exactly four true off-axis circuits, hence require signatures on both signed shores independently."""
from ten_seven_three_pair_box import *
from sympy import Rational
from functools import lru_cache
def ht(z):return tuple((F(a),F(b))for a,b in z)
def choose(D,P,T,rp=False,cache=None):
 C,L,x=prepare(D);B=T[P];n=len(C[0]);b=np.array([fl(q)for q in B]);eq=[];proof={};C0=Matrix(C)
 H0=[i for i in range(32)if B[i]==neg(B[32+i])];eq=H0[:]
 if rp:
  for st,xx in cache.items():
   i=int(st);w=[(a,F(q))for a,q in xx];t=checkv(C,B,w,[-a for a in C[i]]);assert sign(add(t,B[i]))<=0;eq.append(i)
 else:
  for i in range(64):
   if i in H0 or i-32 in H0:continue
   v=linprog(x[i],A_ub=x,b_ub=b,bounds=(None,None),method='highs')
   if not v.success or v.fun<b[i]-1.e-7:continue
   w=ww(v);t=checkv(C,B,w,[-a for a in C[i]])
   if sign(add(t,B[i]))>0:continue
   proof[str(i)]=[(j,str(q))for j,q in w];eq.append(i)
 M=Matrix([C[i]+list(B[i])for i in eq]);r,J=M.rref();assert all(j<n for j in J);free=[i for i in range(n)if i not in J];u=[O]*n;Z=[[F(int(i==v))for i in range(n)]for v in free]
 for k,j in enumerate(J):
  u[j]=F(r[k,n]),F(r[k,n+1])
  for a,f in zip(Z,free):a[j]=F(-r[k,f])
 h0=tuple(sumq0(scale(p,y)for p,y in zip(u,r))for r in C[:32]);dz=[tuple(sum(p*y for p,y in zip(a,r))for r in C[:32])for a in Z]
 return h0,dz,proof
def checkv(C,B,w,g):
 assert all(k>=0 for i,k in w);assert [sum(k*C[i][j]for i,k in w)for j in range(len(g))]==g;return sumq0(scale(B[i],k)for i,k in w)
@lru_cache(None)
def ordinate(j):
 from gale_full_vertex_space import ker
 cols=ref(SS)[0];assert len(cols)==4
 P=[[rr[c]for c in cols]for rr in SS];I=[i for i,q in enumerate(SS)if q[j]==O];tt=ref([P[i]for i in I])[0];assert len(tt)==3
 ids=ref(list(zip(*[P[i]for i in I])))[0];f=[I[i]for i in ids]
 # (P[f,tt])^{-1}, rational over real golden field, extend all coordinates.
 M=[[P[i][x]for x in tt]+[U if f[t]==i else O for t in range(3)]for i in f];R=ref(M)[1];v=[[sumq0(mul(P[i][t],R[l][3+k])for l,t in enumerate(tt))for k in range(3)]for i in range(32)]
 return f,v
def graph(D,h0):
 pts=[{},{}];edges=[]
 for j in range(30):
  if j in D:continue
  f,v=ordinate(j);g=tuple(sub(x,sumq0(mul(a,h0[i])for a,i in zip(rr,f)))for x,rr in zip(h0,v));assert all(x==O for x,rr in zip(g,SS)if rr[j]==O)
  R=[div(x,r[j])for x,r in zip(g,SS)if r[j]!=O];m,M=min(R,key=keyq),max(R,key=keyq);H=(tuple(sub(x,mul(m,r[j]))for x,r in zip(g,SS)),tuple(sub(mul(M,r[j]),x)for x,r in zip(g,SS)));assert all(sign(x)>=0 for t in H for x in t);e=[]
  for k,p in enumerate(H):e.append(pts[k].setdefault(p,len(pts[k])))
  edges.append(tuple(e))
 return 4+sum(map(len,pts)),list(map(len,pts)),edges
def run(all0=False,rep=False):
 T=allmo();source=h/('ten_seven_box_all.json'if all0 else'ten_seven_box_open.json');old=json.loads(source.read_text());f=h/('ten_seven_affine_all.json'if all0 else'ten_seven_affine_open.json');vf=h/('ten_seven_affine_all_geometry.json'if all0 else'ten_seven_affine_open_geometry.json');cache=json.loads(f.read_text())if rep else{};out={};V={};ht=Counter();weights=Counter()
 for ix,(kt,ss)in enumerate(old.items()):
  if ss[0]!='open':continue
  z=list(map(int,kt.split()));D=tuple(z[:4]);P=tuple(zip(z[4::2],z[5::2]));c,Z,pr=choose(D,P,T,rep,cache.get(kt));out[kt]=pr
  n0=graph(D,c)[:2]if not Z else None;ht[len(Z)]+=1
  if n0:weights[n0[0]]+=1
  V[kt]=dict(c=[[str(a),str(b)]for a,b in c],z=[[str(v)for v in zz]for zz in Z],size=n0)
 if not rep:f.write_text(json.dumps(out,separators=(',',':'))+'\n');vf.write_text(json.dumps(V,separators=(',',':'))+'\n')
 else:assert V==json.loads(vf.read_text()) or all(V[t]['size'] is not None and tuple(V[t]['size'])==tuple(json.loads(vf.read_text())[t]['size'])or V[t]==json.loads(vf.read_text())[t]for t in V)
 print('PASS real fifteen-coordinate exact affine-hull restriction for physically feasible common boxes; dimensions',ht,'native4-fixed exact signed endpoint sums at point parameters',weights,flush=True)
if __name__=='__main__':run('--all'in sys.argv,'--replay'in sys.argv)
