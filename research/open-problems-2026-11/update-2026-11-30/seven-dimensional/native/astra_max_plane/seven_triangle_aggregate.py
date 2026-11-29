"""Three-color lifting: aggregate over unordered levels first, then assign individual triangular labels.
Only real, natively checked positive witnesses are claimed."""
import os,sys;from seven_triangle_construct import native,B0,P,milp,Bounds,LinearConstraint,np,json,itertools,Counter,random
from functools import cache
@cache
def choices(h):
 d,a,V=native[h];v=np.array(V);levels=set(V);L=sum(a[:5]);M=3*d-a[5];assert M==d+L;R={tuple(sorted((x,y,M-x-y)))for x in levels for y in levels};R=sorted(R);return R,np.array([[t.count(x)for x in V]for t in R],dtype=int)
def go(idx,H,secs,tries):
 m=14;C=[];J=[];T=[];r=np.random.default_rng(3123+idx);A=[]
 for j,h in enumerate(H):
  Cj,M=choices(h)
  for c,row in zip(Cj,M):C.append(c);J.append(j);T.append(h);A.append(row)
 A=np.vstack([np.array(A).T,np.array([np.array(J)==j for j in range(m)])]).astype(int);Y=np.array([12]*32+[1]*m);E=np.array([np.inf]*32+[1]*m);B=Bounds(0,np.ones(A.shape[1]));L=LinearConstraint(A,Y,E)
 for att in range(tries):
  co=r.random(A.shape[1])*.3-r.random()*np.array([max(0,min(24,int(x.sum())))/24 for x in A[:32].T]);z=milp(co,integrality=np.ones(A.shape[1]),bounds=B,constraints=L,options=dict(time_limit=secs,threads=1,mip_rel_gap=1.,random_seed=144*idx+att));
  if z.x is None:continue
  y=np.rint(z.x).astype(int);assert np.all(A@y>=Y)and sum(y)==14;active=np.flatnonzero(y);cores=[C[j]for j in active];F=[];G=[];O=[]
  for j,(h,t)in enumerate(zip(H,cores)):
   p=sorted(set(itertools.permutations(t)));p=p[:1]if j==0 or (all(len(set(u))==1 for u in cores[:j]))else p;V=np.array(native[h][2]);
   for w in p:F.append(np.concatenate([V==a for a in w]));G.append(j);O.append(w)
  TT=np.vstack([np.array(F).T,np.array([np.array(G)==j for j in range(m)])]).astype(int);yy=[4]*96+[1]*m;uu=[np.inf]*96+[1]*m;zz=milp(np.zeros(len(G)),integrality=np.ones(len(G)),bounds=Bounds(0,1),constraints=LinearConstraint(TT,yy,uu),options=dict(time_limit=2,threads=1,mip_rel_gap=1.))
  if zz.x is None:print('uncolored',idx,att,flush=True);continue
  sel=np.flatnonzero(np.rint(zz.x).astype(int));L0=[]
  for i in sel:
   j=G[i];d,a,_=native[H[j]];s,t,u=O[i];assert s+t+u==3*d-a[5];L0.append(dict(den=d,normal=a[:5]+(d-s,d-t),mult=1))
  for t in [(1,0),(0,1),(1,1)]:L0.append(dict(den=1,normal=(0,)*5+t,mult=1))
  hist=[sum(sum(c for j,c in enumerate(b['normal'])if s>>j&1)==b['den']for b in L0)for s in range(128)];assert hist[0]==0 and min(hist[1:])>=6 and len(L0)==17
  o=dict(n=7,k=6,m=17,source='triangle-three-colors',base=idx,planes=L0);(P/'certificate_examples'/'small7_k6_m17_triangle.json').write_text(json.dumps(o,separators=(',',':'))+'\n');print('YES',idx,att,Counter(hist[1:]),flush=True);return 1
 return 0
if __name__=='__main__':
 L=[list(map(int,l.split()))for l in (B0/'all144k6.txt').read_text().splitlines()];C=list(range(len(L)));random.Random(123).shuffle(C);a,b,s,t=map(int,sys.argv[1:]);
 for i in C[a::b]:
  if go(i,L[i],s,t):break
  print('next',i,flush=True)
