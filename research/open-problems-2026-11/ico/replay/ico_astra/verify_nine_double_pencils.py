"""Opposite native enumeration: root both OFF-square green/red contracted true pairs first; recover their two exterior chord maps, then force a commuting common square by propagating one native point. Numeric coefficients from the true square's single positive affine crossing equation and every other native cross, not a pole representative. Verify all stored rational Farkas weights and assess whether common-label overdraw is necessary."""
from nine_five_double_pencils import *
from itertools import combinations,permutations
from gale_full_vertex_space import ker
def opposite():
 ds=d4();GP=[tuple(g[32+i]for i in range(30))for g in G];allD={tuple(sorted(g[i]for i in d))for d,n,r in ds for g in GP};PV=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];p2={}
 for k,p in enumerate(PV):
  pp=tuple((j,t)for j,t in enumerate(p)if t>=0)
  if len(pp)<4:continue
  for v in combinations(pp,2):assert v not in p2;p2[v]=k
 def extra(d):
  ans=set()
  for p in permutations(d):
   v=tuple(sorted((tuple(p[:2]),tuple(p[2:]))))
   if v in p2:ans.add((p2[v],v))
  return sorted(ans)
 def normal(p):
  s00,s01,s10,s11,*v=p;S=p[:4];aa,bb=p[4:8],p[8:];opts=[]
  for sa in(0,1):
   for sb in(0,1):
    sq=[S[(i^sa)*2+(j^sb)]for i in range(2)for j in range(2)];a=sorted((aa[i+sa],aa[i+1-sa])for i in (0,2));b=sorted((bb[i+sb],bb[i+1-sb])for i in(0,2));opts.append((*sq,*(v for e in a for v in e),*(v for e in b for v in e)))
  return min(opts)
 tabs={d:extra(d)for d in allD};ans=set()
 for d,n,r in ds:
  gs=[g for g in GP if {g[i]for i in d}==set(d)]
  for d1,opts in tabs.items():
   if set(d)&set(d1):continue
   occupied=set(d)|set(d1)
   for a,BB in tabs[d]:
    for b,AA in opts:
     for x in range(30):
      v=PV[a][x];w=PV[b][x];
      if min(v,w)<0:continue
      z=PV[a][w]
      if z<0 or z!=PV[b][v]:continue
      J=(x,v,w,z)
      if len(set(J))!=4 or occupied&set(J):continue
      t=(*J,*(i for j in AA for i in j),*(i for j in BB for i in j));ans.add(min(normal(tuple(g[i]for i in t))for g in gs))
 print('PASS complementary opposite-source enumeration from two disjoint old defect sets to square, independent native labelled chart classes',len(ans),flush=True);return ans
def ablate():
 Cx=opposite();ff=json.loads((h/'nine_five_coupled_double_pencil_boxes.json').read_text());assert Cx=={tuple(map(int,k.split()))for k in ff};ct=Counter();example=None
 for z in sorted(Cx):
  s00,s01,s10,s11,*rr=z;A0=tuple(zip(rr[:4:2],rr[1:4:2]));B0=tuple(zip(rr[4::2],rr[5::2]));D=tuple(sorted(j for e in B0 for j in e));Da=tuple(sorted(j for e in A0 for j in e));ss=z[:4];S0=[[r[j]for j in ss]for r in SS];K=ker(S0);assert len(K)==1;K=tuple(div(v,K[0][0])for v in K[0]);assert [sign(v)for v in K]==[1,-1,-1,1];L01,L10=neg(K[1]),neg(K[2]);V=[];if0=[]
  for oi,la,ex,rr0,d in ((s10,L10,A0,((s00,s10),(s01,s11)),D),(s01,L01,B0,((s00,s01),(s10,s11)),Da)):
   dd=[sub(r[s00],mul(la,r[oi]))for r in SS];U0=[]
   for j,k in (*rr0,*ex):
    u=next(i for i,r in enumerate(SS)if r[j]!=O and r[k]==O);v=next(i for i,r in enumerate(SS)if r[k]!=O and r[j]==O);l0,l1=div(dd[u],SS[u][j]),div(neg(dd[v]),SS[v][k]);assert sign(l0)>0 and sign(l1)>0;assert all(sub(mul(l0,r[j]),mul(l1,r[k]))==dt for r,dt in zip(SS,dd));U0.append([mul(l0,r[j])for r in SS])
   b=tuple(min(v,key=keyq)for v in zip(*U0))+tuple(neg(v)if sign(v)>0 else O for v in dd);V.append(b);M,L,a=prepare(d);if0.append(propose(M,L,a,b)[0])
  H0,ls,_=prepare(D);H1,ls1,_=prepare(Da);n=len(H0[0]);m=len(H1[0]);M=[r+[0]*m for r in H0]+[[0]*n+r for r in H1]+[a+b for a,b in zip(H0[:32],H1[:32])];bb=(*V[0],*V[1],*(r[s00]for r in SS));c=ff[' '.join(map(str,z))];assert c[0]=='contradiction'and check(M,bb,[(i,F(t))for i,t in c[1]])<0;ct[tuple(if0)]+=1
  if if0==['open','open']:example=z
 print('PASS native exact same-slot coupling all',len(Cx),'and separate-box ablation',ct,'last genuine joint-only example',example,flush=True)
if __name__=='__main__':ablate()
