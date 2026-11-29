"""Only two opposite common native square entries are true. Neither of the two other physical classes is forced to be native. The two off-axis pencils each have two native chords, so their homogeneous differences are known up to strict scale. A normalized diagonal closes in four real coordinates, including all proportional/ideal pole branches."""
from nine_five_three_shared_corners import *
from ten_seven_three_pair_box import *
from ten_seven_center3_real_faces import tables
from functools import lru_cache
import numpy as np
PH=ref(list(zip(*SS)))[0];assert len(PH)==4
@lru_cache(None)
def gp(P):
 (i,j),(k,l)=P;pv,rr=ref([[b,c,neg(d),a]for a,b,c,d in ([q[t]for t in(i,j,k,l)]for q in [SS[x]for x in PH])]);assert pv==[0,1,2];v,w,z=[a[-1]for a in rr[:3]];assert all(sign(t)>0 for t in(v,w,z));d=tuple(sub(a[i],mul(v,a[j]))for a in SS);assert all(x==sub(mul(w,a[k]),mul(z,a[l]))for x,a in zip(d,SS));up=tuple(min((a[i],mul(w,a[k])),key=keyq)for a in SS);return d,up
def md(v):
 q=lcm(*(F(x).denominator for t in v for x in t));return tuple((int(a*q)+118*int(b*q))%251 for a,b in v)
VP=np.asarray([md(tuple(SS[i][j]for i in PH))for j in range(30)],dtype=np.int64)
def crossmod(A,B):
 A=md(tuple(A[i]for i in PH));B=md(tuple(B[i]for i in PH));# 30x30 determinant menu
 T=np.zeros((4,4),dtype=np.int64)
 for i,j,k,l in permutations(range(4)):
  v=(i,j,k,l);s=1-2*(sum(a>b for t,a in enumerate(v)for b in v[t+1:])%2);T[k,l]+=s*A[i]*B[j]
 G=VP@T@VP.T%251;return [(i,j)for i in range(30)for j in range(30)if i!=j and G[i,j]==0]
def gen():
 S=d4();GS=[tuple(g[i+32]for i in range(30))for g in G];gs0={tuple(sorted(g[i]for i in d)):(d,tuple(g.index(t)for t in range(30)))for d,n,r in S for g in GS};maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];p2={}
 for i,mp in enumerate(maps):
  ps=[(j,k)for j,k in enumerate(mp)if k>=0]
  for e in combinations(ps,2):p2[e]=i
 @lru_cache(None)
 def options(d):
  U=set()
  for y in permutations(d):
   z=tuple(sorted((tuple(y[:2]),tuple(y[2:]))))
   if z in p2:U.add((z,p2[z]))
  return U
 @lru_cache(None)
 def polepair(P,Q):
  A=gp(P)[0];B0=gp(Q)[0];aa=[A[i]for i in PH];bb=[B0[i]for i in PH];pp=next(i for i,a in enumerate(aa)if a!=O)
  if all(mul(a,bb[pp])==mul(aa[pp],b)for a,b in zip(aa,bb)):
   f=maps[p2[P]];return [(i,j)for i,j in enumerate(f)if j>=0]+[(j,i)for i,j in enumerate(f)if j>=0]
  return crossmod(A,B0)
 @lru_cache(None)
 def geomphase(d,p,x,y):
  rep,g=gs0[d];F,flip,_=tab(rep);return F(zero([g[x],*[g[j]for j,k in p]]))&F(zero([g[y],*[g[k]for j,k in p]]))&flip(F(zero([g[j]for j in p[0]])))&flip(F(zero([g[j]for j in p[1]])))
 @lru_cache(None)
 def tab(d):return tables(tuple(d))
 V=set();cc=Counter()
 for D,n,r in S:
  dm=set(D);gs=[g for g in GS if {g[j]for j in D}==dm];Q=set();ct=Counter()
  for d in gs0:
   dm2=set(d)
   if dm2&dm:continue
   for BP,ib in options(D):
    for AP,ia in options(d):
     occ=dm|dm2
     for x,y in polepair(AP,BP):
      if x in occ or y in occ:continue
      ct['valid necessary bracket']+=1
      if not geomphase(D,AP,x,y)or not geomphase(d,BP,x,y):continue
      ct['both native phases']+=1
      def norm(g):
       a=sorted((g[i],g[j])for i,j in AP);b=sorted((g[i],g[j])for i,j in BP);c=sorted((j,i)for i,j in a);d0=sorted((j,i)for i,j in b);return min((g[x],g[y],*(k for p in a for k in p),*(k for p in b for k in p)),(g[y],g[x],*(k for p in c for k in p),*(k for p in d0 for k in p)))
      Q.add(min(norm(g)for g in gs))
  if Q or ct:print('D4, opposite true square corners',D,ct,'physical orbits',len(Q),flush=True)
  cc.update(ct);V|=Q
 print('complete necessary projective diagonal class census',cc,'unique',len(V),flush=True);return V
def one(z):
 x,y=z[:2];AP=tuple(zip(z[2:6:2],z[3:6:2]));BP=tuple(zip(z[6::2],z[7::2]));D=tuple(sorted(j for a in BP for j in a));db=tuple(sorted(j for a in AP for j in a));ds=[];us=[];solo=[]
 for P,de in ((AP,D),(BP,db)):
  d,u=gp(P);ds.append(d);up=list(u)
  for i,r in enumerate(SS):
   if r[x]==O:up[i]=O
   if r[y]==O:up[i]=min((d[i],up[i]),key=keyq)
  b=tuple(up)+tuple(neg(t)if sign(t)>0 else O for t in d);H,L,aa=prepare(de);g=propose(H,L,aa,b);solo.append(pack(g))
  if g[0]!='open':return ['one-axis',len(solo)-1,*pack(g)]
  us.append(u)
 A,B0=ds;pv,rr=ref([[A[j],B0[j],SS[j][y],SS[j][x]]for j in PH])
 if 3 in pv:return ['no physical linear solution']
 if len(pv)<3:return ['singular genuine axes',*pv]
 t,u,v=[r[3]for r in rr[:3]]
 if min(sign(t),sign(u),sign(v))<=0:return ['bad calibrated sign']
 assert all(sub(sub(r[x],mul(t,a)),mul(u,b))==mul(v,r[y])for r,a,b in zip(SS,A,B0))
 dims=[];Bds=[]
 for d,up,fac,de in [(A,us[0],t,D),(B0,us[1],u,db)]:
  delta=tuple(mul(fac,z)for z in d);upper=tuple(min((mul(fac,v0),r[x],add(mul(v,r[y]),delta[i])),key=keyq)for i,(v0,r)in enumerate(zip(up,SS)));lo=tuple(neg(z)if sign(z)>0 else O for z in delta);Bds.extend((*upper,*lo));dims.append(prepare(de)[:2])
 H,L=dims[0];W,K=dims[1];n=len(H[0]);m=len(W[0]);C=[a+[0]*m for a in H]+[[0]*n+a for a in W]+[a+b for a,b in zip(H[:32],W[:32])];ls=[a+[0]*m for a in L]+[[0]*n+a for a in K];Bds.extend(r[x]for r in SS);g=propose(C,ls,np.asarray(C,float),Bds);return ['joint',*pack(g)]
def go():
 V=gen();ct=Counter();R={}
 for i,z in enumerate(sorted(V)):
  s=one(z);k=' '.join(map(str,z));R[k]=s;ct[(s[0],s[2]if s[0]=='one-axis'else s[1]if s[0]=='joint'else'')]+=1
  if i%1000==0:print('actual metric diagonal branches',i,ct,flush=True)
 (h/'nine_five_opposite_two_pencil_boxes.json').write_text(json.dumps(R,separators=(',',':'))+'\n');print('PASS explicitly retaining singular or nonexcluded diagonal alternatives, total',ct,flush=True)
if __name__=='__main__':go()
