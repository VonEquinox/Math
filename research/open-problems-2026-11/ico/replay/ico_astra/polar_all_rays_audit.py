"""Independently audit all used golden cone catalogue support rays by reversed equality order/rank-based adjacency. No optimizer."""
from polar_dd_audit import H,A,I
from polar_line_residual import equations
from pathlib import Path
import subprocess,sys
here=Path(__file__).resolve().parent
def main():
 P=[1000000009,1000000021,1000000181];R=[691504013,51197667,137841]
 # elementary deterministic trial division (primes ~1e9) plus explicit norm bound
 from math import isqrt,prod
 assert all(all(p%i for i in range(2,isqrt(p)+1))for p in P)and len(set(P))==3 and all((a*a-a-1)%p==0 for p,a in zip(P,R))and prod(P)>9**24
 X=[];D=[]
 root=here/'polar_dd_ray_cache'
 for f in sorted(root.glob('*.dat')):
  ds=[]if f.stem=='empty'else list(map(int,f.stem.split('_')));q=equations(ds,H,A,I);assert len(q)<=24 and all(sum(v!=0 for v in r)<=5 for r in q);D.append((f,ds));X+=[' '.join(map(str,[len(q),*(v for row in q for v in row)]))]
 kw={}if len(sys.argv)<2 else {'timeout':int(sys.argv[1])}
 EX='/tmp/ico_polar_rankdd';subprocess.run(['g++','-O3','-std=c++17',str(here/'polar_gamma_dd_rank.cpp'),'-lgmpxx','-lgmp','-o',EX],check=True)
 p=subprocess.Popen([EX],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
 from threading import Thread
 def feed():
  p.stdin.write('\n'.join(X)+'\n');p.stdin.close()
 T=Thread(target=feed);T.start();count=0;nr=0
 for (f,d),l in zip(D,p.stdout):
  n,_,_,*r=map(int,l.split());h,_,_,*rs=map(int,f.read_text().split());assert n==h==len(r)and r==rs,(d,n,h);nr+=n;count+=1
  if count%50==0:print('alternate 3-prime golden DD exact catalogues',count,flush=True)
 T.join();assert p.wait(**kw)==0 and count==len(D);print('PASS full independent golden rank-DD ray catalogue audit',count,'cones',nr,'rays',flush=True)
if __name__=='__main__':main()
