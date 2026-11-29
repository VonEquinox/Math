"""Independent integer certificates for the dense-mirror necessity. Rebuild every literal native coordinate pencil, all true oriented H3 hemispheres, every source immutable multiplicity and every actually refuted Hall alternative. Does not use a matching/max-flow routine in the verification! A mask witnesses strictly too many target vertices for all adjacent permitted short circuits plus at most 20 long ones."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import subprocess,sys,os
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"ico_mining"))
from construct_ico import build,cross,diff,dot,O
h=Path(__file__).resolve().parent
def verify():
 V,_=build();G=Path('/tmp/ico_grid.dat');four={p for p in combinations(range(30),4)if dot(cross(diff(V[p[1]],V[p[0]]),diff(V[p[2]],V[p[0]])),diff(V[p[3]],V[p[0]]))==O};archive={tuple(map(int,l.split()))for l in G.read_text().splitlines()[1:]};assert archive==four
 subprocess.run([sys.executable,h/'eight_physical_mirror_pencils.py','--fresh'],check=True);subprocess.run([sys.executable,h/'eight_mirror_orientation_profiles.py'],check=True);print('PASS four-point incidence regenerated from physical coordinates, every exterior pencil rebuilt and every tuple of 1,2,3 genuine oriented mirrors re-enumerated.',flush=True)
 A={};S=(h/'eight_mirror_orientations.dat').read_text().splitlines();it=iter(S);FS={}
 for n in range(1,4):
  m,k=map(int,next(it).split());assert m==n;B=[];K=3**n;D=[tuple(i//(3**r)%3 for r in range(n))for i in range(K)];FS[n]=[sum(1<<j for j,b in enumerate(D)if all(not x or y==x for x,y in zip(a,b)))for a in D]
  for line in range(k):
   q=list(map(int,next(it).split()));B.append((q[1:1+n],q[1+n:1+n+n*n],q[1+n+n*n:]))
  A[n]=B
 cuts={};views=0;ineq=0
 for l in(h/'eight_mirror_hall_cuts.dat').open():
  w=list(map(int,l.split()));n,kk=w[:2];ky=tuple(w[2:2+kk]);assert ky[0]==n and ky not in cuts;q=ky[1:1+n*n];cc=ky[1+n*n:];z=w[2+kk];v=w[3+kk:];K=3**n;assert len(v)==z==len(A[n]) and len(cc)==2*K
  for X,(roots,ang,phy)in zip(v,A[n]):
   views+=1
   if X==0:
    assert any((q[i*n+j]==1 and roots[i]//2==roots[j]//2)or(q[i*n+j]==2 and ang[i*n+j]!=0)for i in range(n)for j in range(i));continue
   assert 0<X<1<<K;R=[j for j,u in enumerate(FS[n])if X&u];d=sum(phy[i]for i in range(K)if X>>i&1);s=sum(cc[i]for i in R);l0=sum(cc[i+K]for i in R);assert d>s+min(l0,20);ineq+=1
  cuts[ky]=1
 out={};target={int(v[0])for l in(h/'eight_mirror_capacity.dat').read_text().splitlines()if(v:=l.split())and v[1]=='1'};st=Counter();cover=set();nr=0
 for l in(h/'eight_reduced_30.dat').open():
  w=l.split();idx,ix,z=map(int,w[:3]);g=[-1]*z
  for i,v in enumerate(w[3]):g.extend([i]*(ord(v)-97))
  N,h0=map(int,w[4:6]);C=tuple(map(int,w[6:]));D=set(C);assert len(C)==len(D)==N and sum(c.bit_count()<=3 for c in C)==h0 and len(g)==11;P=[];ng=0
  for d in set(g)-{-1}:
   I=[j for j,x in enumerate(g)if x==d]
   if len(I)<2:continue
   I.sort();u=I[0];C0=[x for x in C if x>>u&1];ns=sum(c.bit_count()<=3 for c in C0);lb=max(len(C0)-(N-30),ns-(h0-10))
   for a,b in combinations(I,2):
    assert all(x^(1<<a)^(1<<b)in D and not(x>>b&1)for x in C if x>>a&1)
   if lb>=6:ng+=1;P.extend((u,v)for v in I[1:])
  P.sort();st[ng]+=1;nr+=1
  if not P:continue
  n=len(P);K=3**n;q=[0]*(n*n);cc=[0]*(2*K)
  for (i,(a,b)),(j,(d,e))in combinations(enumerate(P),2):
   if a==d:val=1
   else:
    Z=[x for x in C if x>>a&1 and x>>d&1];val=2 if max(len(Z)-(N-30),sum(c.bit_count()<=3 for c in Z)-(h0-10))>=1 else 0
   q[i*n+j]=q[j*n+i]=val
  for c in C:
   k=sum((2 if c>>a&1 else 1 if c>>b&1 else 0)*3**i for i,(a,b)in enumerate(P));cc[k+(0 if c.bit_count()<=3 else K)]+=1
  key=(n,*q,*cc)
  if key in cuts:cover.add(idx)
 assert nr==151197 and st=={0:23116,1:54858,2:64164,3:9059};assert target==cover and len(cover)==25127
 print('PASS no-flow verification of all 25,127 native-mirror chart exclusions: distinct elementary profile certificates',len(cuts),'oriented cases',views,'strict integer demand > short + min(20,long) cuts',ineq,'all others proved impossible by a compulsory true rectangle or three distinct outer vertices. 128081 forced-mirror charts do NOT count as 128081 exclusions.',flush=True)
if __name__=='__main__':verify()
