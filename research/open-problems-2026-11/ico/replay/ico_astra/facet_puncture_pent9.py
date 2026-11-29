"""Pentagonal facet removal, all intersecting-rich and all nonintersecting strata on 9 true directions with a repeated axis. Extra coordinate arrangement proof for exactly one 5-line plus four affine points. Source-oriented degeneracies are not declared generic."""
from pathlib import Path
from itertools import combinations,product,permutations,combinations_with_replacement
from fractions import Fraction as Q
from functools import cmp_to_key
import sys,subprocess,os
h=Path(__file__).resolve().parent;O=Path('/tmp/ico_punc9');N=h/'nine_intersect';D=h/'puncture10';T=list(combinations(range(9),3));sg=lambda x:(x>0)-(x<0)
def prep3():
 s=(h/'nine_native_intersection_extensions.cpp').read_text().replace('zeros<6','zeros!=3');p=O/'old3.cpp';p.write_text(s);e=O/'old3';subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,N/'eight_all.dat',O/'extra3.dat'],check=True)
def det(u,v,w):return u[0]*(v[1]*w[2]-v[2]*w[1])+u[1]*(v[2]*w[0]-v[0]*w[2])+u[2]*(v[0]*w[1]-v[1]*w[0])
def shape(v):return tuple(sg(det(v[i],v[j],v[k]))for i,j,k in T)
def sample(z):
 w=sorted(set(map(Q,z)));return [w[0]-1,*w,*[(a+b)/2 for a,b in zip(w,w[1:])],w[-1]+1]
def arcs(X):
 V=[]
 from math import gcd
 for i,j in combinations(range(4),2):
  a=X[i][0]-X[j][0];b=X[i][1]-X[j][1];s=sg(b)or sg(a);a,b=a*s,b*s;v=(int(a*b.denominator*a.denominator),int(b*b.denominator*a.denominator));g=gcd(*v);V.append(tuple(j//g for j in v))
 V=sorted(set(V),key=cmp_to_key(lambda p,q:-sg(p[0]*q[1]-p[1]*q[0])));assert len(V)>=3
 return [(v, V[i+1] if i+1<len(V)else tuple(-x for x in V[0]))for i,v in enumerate(V)]
def nativeless():
 A=set();subs=0;base=0;H={}
 for x in sample([-1,0,1]):
  for y in sample([0,1,-x,1-x]):
   if x==0 or y==0 or x+y==1:continue
   X=[(Q(0),Q(0)),(Q(1),Q(0)),(Q(0),Q(1)),(x,y)];L=arcs(X);gb=tuple((Q(u),Q(v),Q(1))for u,v in X);sig=tuple(sg(det(gb[i],gb[j],gb[k]))for i,j,k in combinations(range(4),3));base+=1
   # Every arrangement edge, vertex, open sector was sampled. 5 ideal distinct points may share a gap in arbitrary order, but cannot equal an observed finite secant direction (would create a second actual rich line through an actual point on the five-line).
   for J in combinations_with_replacement(range(len(L)),5):
    v=[]
    for k,(p,q)in enumerate(L):
     n=J.count(k)
     for j in range(1,n+1):v.append(tuple((n+1-j)*a+j*b for a,b in zip(p,q))+(0,))
    # assign each of the five ideal directions arbitrary signs only in later 10-slot enumeration.
    A.add(shape(tuple(tuple(int(4*c)for c in p)for p in gb)+tuple(v)));subs+=1
 H['5+1+1+1+1']=len(A)
 for a,b in[(5,4),(5,3),(4,4)]:
  B=set()
  for J in combinations(range(a+b),a)if a+b<9 else [tuple(range(a))]:
   v=[(i,1,0)for i in J]+[(-i,0,1)for i in range(a+b)if i not in J];
   if a+b<9:v.append((0,-1,-1))
   B.add(shape(v))
  H[f'{a}+{b}']=len(B);A|=B
 (O/'p9separate_charts.dat').write_text(''.join(str(i)+' '+' '.join(map(str,r))+'\n'for i,r in enumerate(sorted(A))));print('PASS complete separate rich families, four finite points on 6-line affine direction-order arrangement, real exact edge placements',base,'weakly repeated gap allocations',subs,'signed chart counts',H,'distinct labeled union',len(A),flush=True)
def scanraw(k,step):
 s=(h/'nine_zero_native_independent.cpp').read_text().replace('assert(ac==5)','assert(ac==6)').replace('int old,nz,deg,','ofstream save(av[5]);int old,nz,deg,').replace('int h=1+mix+','int h=mix+').replace('if(h<10)','if(h<6)').replace('11-a-b+a*b<12','10-a-b+a*b<11').replace('if(n>=30)overflow++;','if(n>=31){overflow++;save<<old<<" "<<hash<<" "<<s<<" "<<p<<" "<<mix<<" "<<h<<" "<<n<<"\\n";}').replace('vertices incl zero','vertices no zero').replace('cases reaching 30','cases reaching 31');p=O/f'pent9{k}.cpp';p.write_text(s);e=O/f'ps{k}';subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True)
 for name,fp in [('six',N/'all_extensions.dat'),('ff',O/'extra45.dat'),('three',O/'extra3.dat')]:subprocess.run([e,N/'eight_all.dat',fp,str(k),str(step),O/f'psurv_{name}_{k}.dat'],check=True)
def sepgo():
 nativeless();s=(h/'facet_puncture_low_dirs.cpp').read_text().replace('array<int,8>,8>,8>','array<int,9>,9>,9>').replace('array<int,16>','array<int,18>');p=O/'large9.cpp';p.write_text(s);e=O/'large9';subprocess.run(['g++','-std=c++17','-O3',p,'-o',e],check=True);subprocess.run([e,'9',O/'p9separate_charts.dat',O/'p9separate_sur.dat','6'],check=True)
if __name__=='__main__':
 if len(sys.argv)==2 and sys.argv[1]=='3':prep3()
 elif sys.argv[1]=='sep':sepgo()
 else:scanraw(*map(int,sys.argv[1:]))
