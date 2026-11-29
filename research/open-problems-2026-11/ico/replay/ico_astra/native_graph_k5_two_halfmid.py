"""Two one-factor hinge shores, each fixed target profile; one scalar per compatible residual row, never replace it by its cap without branching. All four opposite-corner rank-one differences are bilinear in two independent row scalars and can be bounded exactly by evaluating endpoints. If a cap case is chosen, its low cells vanish simultaneously. Full actual support encoded, not falsely inflated across optional zeros."""
from pathlib import Path
from itertools import combinations
from math import lcm
from fractions import Fraction
import sys,json,os,subprocess,hashlib
from refined_cnf import load
from residual_screen import sign,mul,sub,div
p=Path(__file__).resolve().parent;D=p/'nativeGraph';K=9;O=(0,0)
def data():
 src=json.load((D/'forced233699955_1.json').open());S=[[tuple(v)for v in w]for w in src['S']];support=[{j for j,z in enumerate(w)if z!=O}for w in S];n=30;a,b=[k for k,v in enumerate(support)if len(v)==10];assert not(support[a]&support[b]);rows=[];ri=[]
 for i,r in enumerate(S):
  if i in(a,b):continue
  ks=[s for s in [a,b]if support[s]<=support[i]];assert len(ks)<=1;lo=list(r)
  if ks:
   s=ks[0];rat=[div(r[j],S[s][j])for j in support[s]];v=next(x for x in rat if all(sign(sub(x,y))<=0 for y in rat));lo=[sub(x,mul(v,y))for x,y in zip(r,S[s])];assert any(lo[j]==O for j in support[s])and all(sign(x)>=0 for x in lo)
  d=lcm(*(Fraction(z).denominator for Q in [r,lo]for t in Q for z in t));rows.append([[tuple(int(z*d)for z in t)for t in q]for q in(r,lo)]);ri.append(i)
 return rows,ri
def encode(f,deep=False):
 V,ri=data();ns=len(V);nc=30;P=[(i,j)for i,rs in enumerate(V)for j,x in enumerate(rs[0])if x!=O];L=[(i,j)for i,j in P if V[i][1][j]!=O];hard=set(L);opt=set(P)-hard;Pset=set(P);Z={(i,j)for i in range(ns)for j in range(nc)}-Pset;E=[[s for s,(a,b)in enumerate(L[:t])if(i,b)in Z or(a,j)in Z]for t,(i,j)in enumerate(L)];w='\n'.join([str(len(L)),*[' '.join(map(str,[a,len(v),*v]))for a,v in enumerate(E)]]);ex=Path('/tmp/ico9sixpure/nativeGF');assert ex.exists();v=subprocess.run([ex,'10','5000000'],text=True,input=w,capture_output=True,check=True).stdout.split();A=[L[int(t)]for t in v[3:]];print('native 22x30 residual endpoints true min-positive',len(L),'optional',len(opt),'fixed-zero',len(Z),'rigorous mandatory fool set',len(A),A,flush=True)
 if len(A)>K:return
 names={};C=[]
 def vn(*s):
  if s not in names:names[s]=len(names)+1
  return names[s]
 def add(*l):C.append(l)
 H=range(K);vary={i for i in range(ns)if V[i][0]!=V[i][1]};cap={i:vn('row_at_cap',i)for i in vary};opby={i:sorted(j for k,j in opt if k==i)for i in vary};at=[[vn('a',i,k)for k in H]for i in range(ns)];bt=[[vn('b',j,k)for k in H]for j in range(nc)];z={p:[vn('z',*p,k)for k in H]for p in P};priv={p:[vn('t',*p,k)for k in H]for p in P}
 for i,j in Z:
  for k in H:add(-at[i][k],-bt[j][k])
 for q in P:
  i,j=q;zz=z[q];pp=priv[q]
  if q in hard:add(*zz)
  else:
   add(cap[i],*zz)
   for v in zz:add(-cap[i],-v)
  for k in H:
   v=zz[k];t=pp[k];a=at[i][k];b=bt[j][k];add(-a,-b,v);add(-v,a);add(-v,b);add(-t,v);add(t,-v,*[u for l,u in enumerate(zz)if l!=k])
   for l,u in enumerate(zz):
    if l!=k:add(-t,-u)
 # Both independently width>=10 half-lifts need the single opposite-exclusive label and ALL nine of the rest. The true central ten columns need >=7 labels by archived width-six DRAT, and every width-eleven original factor hits >=2 columns by single-column deletion rank+. All are monotone support constraints and remain necessary under enlargement inside the true zero pattern.
 X=json.load((D/'forced233699955_1.json').open());rt=[{j for j,x in enumerate(r)if any(x)}for r in X['S']];TT=[r for r in rt if len(r)==10];assert len(TT)==2 and not TT[0]&TT[1];mid=set(range(30))-TT[0]-TT[1];assert len(mid)==10
 for k in H:
  for ss in TT:add(*(bt[j][k]for j in sorted(set(range(30))-ss)))
  for j in range(30):add(*(bt[l][k]for l in range(30)if j!=l))
 for s in combinations(H,3):add(*(bt[j][k]for k in s for j in sorted(mid)))
 for k,(i,j)in enumerate(A):add(at[i][k]);add(bt[j][k])
 # Maximize rectangles only inside the *actual* binary support selected by per-row cap flags. A prospective extension preserves all genuinely-zero cells iff it avoids universal zero cells and optional cell zeros at caps.
 for i in range(ns):
  for k in H:
   ids=[bt[j][k]for j in range(nc)if(i,j)in Z];op=opby.get(i,[])
   if op:add(at[i][k],*ids,cap[i]);add(at[i][k],*ids,*(bt[j][k]for j in op))
   else:add(at[i][k],*ids)
 for j in range(nc):
  for k in H:
   ids=[at[i][k]for i in range(ns)if(i,j)in Z]
   for i in vary:
    if (i,j)in opt:
     v=vn('capAndRow',i,k);add(-v,cap[i]);add(-v,at[i][k]);add(v,-cap[i],-at[i][k]);ids.append(v)
   add(bt[j][k],*ids)
 for k in range(len(A),K-1):
  w=None
  for i in range(ns):
   a,b=at[i][k:k+2];pref=[]if w is None else[-w];add(*pref,-a,b);w=vn('lex',i,k);add(*pref,-a,-b,w);add(*pref,a,b,w)
 heavy={q:[vn('half',*q,k)for k in H]for q in P}
 for q in P:
  hs=heavy[q];vs=z[q]
  for k in H:add(-hs[k],vs[k]);add(-priv[q][k],hs[k])
  if q not in hard:continue
  # If no half-owner was selected, every subset of two possible owners must leave at least one other covering rectangle, hence there are >=3 supporters.
  for i,j in combinations(H,2):add(*hs,*(vs[k]for k in H if k!=i and k!=j))
 strong=conditional=0
 for (i,j),(a,b)in combinations(P,2):
  if i==a or j==b or(i,b)in Z or(a,j)in Z:continue
  for den in (1,2,4):
   det=[[sign(sub(mul(V[i][s][j],V[a][q][b]),mul((den,0),mul(V[i][s][b],V[a][q][j]))))for q in (0,1)]for s in(0,1)]
   # cap_FALSE denotes s in [0,1); endpoint at 1 is not included. Weighted positive bilinear interpolation, including the lower endpoint, gives strict positivity throughout whenever det[0,0]>0 and all 4 are >=0. At a cap_TRUE only s=1 matters.
   bad=[]
   for u in (0,1) if i in vary else (0,):
    for w0 in (0,1)if a in vary else(0,):
     ss=(1,)if u else(0,1);tt=(1,)if w0 else(0,1);ok=det[u][w0]>0 and all(det[k][l]>=0 for k in ss for l in tt)
     if ok:bad.append((u,w0))
   if not bad:continue
   all0=(2 if i in vary else 1)*(2 if a in vary else 1);pair=[(priv[i,j],priv[a,b])]if den==1 else([(priv[i,j],heavy[a,b]),(heavy[i,j],priv[a,b])]if den==2 else[(heavy[i,j],heavy[a,b])])
   if len(bad)==all0:
    strong+=1
    for pr,qr in pair:
     for k in H:add(-pr[k],-qr[k])
   else:
    for s,t in bad:
     c=([(-1 if s else 1)*cap[i]]if i in vary else[])+([(-1 if t else 1)*cap[a]]if a in vary else[]);conditional+=1
     for pr,qr in pair:
      for k in H:add(*c,-pr[k],-qr[k])
 print('PASS exact two-shore capacities, all endpoint relative open cases (strict detections unconditional/conditional)',strong,conditional,'SAT variables/clauses',len(names),len(C),flush=True)
 with open(f,'w')as w:
  print('p cnf',len(names),len(C),file=w)
  for c in C:print(*c,0,file=w)
 (D/'K5twoShoreHM.json').write_text(json.dumps({'a':A,'rows':ri,'sha256':hashlib.sha256(Path(f).read_bytes()).hexdigest()},separators=(',',':')))
if __name__=='__main__':encode(sys.argv[1])
