"""Opposite rooting by the ordered triple of actual common vertices, not by an off-axis four-defect set. Explicitly solve the two true signed common-pole equations afresh; leave the fourth unmarked or coincident projected point anywhere in closed P. Check every rational Farkas certificate."""
from nine_five_three_shared_corners import *
from nine_five_opposite_corners import gp,PH
def verify():
 ds=d4();GS=[tuple(g[32+i]for i in range(30))for g in G];Drep={tuple(sorted(g[i]for i in d)):(d,tuple(g.index(t)for t in range(30)))for d,n,r in ds for g in GS};R0=set(permutations(range(30),3));roots=[];maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];jj={}
 while R0:
  e=next(iter(R0));o={tuple(g[j]for j in e)for g in GS};assert o<=R0;R0-=o;roots.append(min(o))
 @lru_cache(None)
 def tab(d):return tables(tuple(d),True)
 def phase(D,near,far,C):
  rp,g=Drep[D];F,flip,_=tab(rp);q=F(zero([g[i]for i in near]))&F(zero([g[i]for i in far]))
  for a,b in C:q&=flip(F(zero((g[a],g[b]))))
  return q
 for i,mp in enumerate(maps):
  pairs=[(j,k)for j,k in enumerate(mp)if k>=0]
  if len(pairs)>=3:
   for j,k in pairs:jj.setdefault((j,k),[]).append((i,tuple(pairs)))
 @lru_cache(None)
 def opts(x,y,z):
  R=[]
  for i,p in jj.get((x,y),[]):
   q=[v for v in p if not(set(v)&{x,y,z})]
   for a,b in combinations(q,2):
    d=tuple(sorted([*a,*b]))
    if d not in Drep:continue
    rr=tuple(sorted((a,b)));delta=gp(((x,y),a))[0];R.append((rr,d,delta))
  return R
 Z=set()
 for x,y,z in roots:
  for AP,d1,da in opts(x,z,y):
   for BP,d,db in opts(x,y,z):
    if set(d)&set(d1):continue
    t=tuple(sub(sub(r[x],a),b)for a,b,r in zip(da,db,SS));assert any(u!=O for u in t)or not any(sign(u)<0 for u in t)
    if not any(sign(u)>0 for u in t)or any(sign(u)<0 for u in t):continue
    if not phase(d,[x,y,*[i for i,j in AP]],[z,*[j for i,j in AP]],[(x,z),*AP]):continue
    if not phase(d1,[x,z,*[i for i,j in BP]],[y,*[j for i,j in BP]],[(x,y),*BP]):continue
    rp=Drep[d][0];gp0=[g for g in GS if {g[i]for i in d}==set(rp)]
    def norm(g):
     a=sorted((g[i],g[j])for i,j in AP);b=sorted((g[i],g[j])for i,j in BP);return (g[x],g[y],g[z],*(i for q in a for i in q),*(i for q in b for i in q))
    Z.add(min(norm(g)for g in gp0))
 ff=json.loads((h/'nine_five_L_double_boxes.json').read_text());assert Z=={tuple(map(int,k.split()))for k in ff};print('PASS independent ordered native 3-point triangle root geometries',len(roots),'same true two-pencilled, physical (not forced native) fourth-corner models',len(Z),flush=True);ct=Counter()
 for z0 in Z:
  x,y,z=z0[:3];AP=tuple(zip(z0[3:7:2],z0[4:7:2]));BP=tuple(zip(z0[7::2],z0[8::2]));D=tuple(sorted(i for q in BP for i in q));D1=tuple(sorted(i for q in AP for i in q));dt=[gp(((x,z),AP[0]))[0],gp(((x,y),BP[0]))[0]];la=[]
  for d,j in zip(dt,(z,y)):
   i=next(i for i,r in enumerate(SS)if r[x]==O and r[j]!=O);la.append(div(neg(d[i]),SS[i][j]))
  H1,L,_=prepare(D);H2,K,_=prepare(D1);n,m=len(H1[0]),len(H2[0]);H=[v+[0]*m for v in H1]+[[0]*n+v for v in H2]+[a+b for a,b in zip(H1[:32],H2[:32])];B0=[];oo=[]
  for i,(P,far,orphan,DD) in enumerate(((AP,z,y,D),(BP,y,z,D1))):
   d=dt[i];Q=[[r[x]for r in SS],[mul(la[1-i],r[orphan])for r in SS]]
   for j,k in P:
    a=next(a for a,r in enumerate(SS)if r[k]==O and r[j]!=O);b=next(a for a,r in enumerate(SS)if r[j]==O and r[k]!=O);p=div(d[a],SS[a][j]);q=div(neg(d[b]),SS[b][k]);assert sign(p)>0 and sign(q)>0;assert all(sub(mul(p,r[j]),mul(q,r[k]))==v for v,r in zip(d,SS));Q.append([mul(p,r[j])for r in SS])
   bb=tuple(min(v,key=keyq)for v in zip(*Q))+tuple(neg(t)if sign(t)>0 else O for t in d);B0.extend(bb);C,L,A=prepare(DD);oo.append(propose(C,L,A,bb)[0])
  B0.extend(r[x]for r in SS);v=ff[' '.join(map(str,z0))];assert v[0]=='contradiction'and check(H,B0,[(i,F(q))for i,q in v[1]])<0;ct[tuple(oo)]+=1
 print('PASS all true L-configuration numerical cells strictly impossible',len(Z),'two separate-box ablation',ct,flush=True)
if __name__=='__main__':verify()
