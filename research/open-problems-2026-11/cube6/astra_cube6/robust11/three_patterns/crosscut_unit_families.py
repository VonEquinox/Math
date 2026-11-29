"""All h=1 cases in which every ordinary sheet has full weight and exactly the marked crossing cut hits q. Enumerate shape families of the away rows not double-unit."""
from pathlib import Path
from ast import literal_eval
from itertools import combinations_with_replacement
from collections import defaultdict
import subprocess,sys
p=Path(__file__).resolve().parent;R=[literal_eval(l)for l in(p/'cut-mixed-unit-source.txt').read_text().splitlines()];Y={int(l.split()[0]):tuple(map(int,l.split()[3:]))for l in(p/'pair-mitm-bil.in').read_text().splitlines()[1:63]}
def lev(s):
 a=(s&3).bit_count();b=(s&~3).bit_count()
 if a==2:a=0;b=5-b
 elif a==1:b=min(b,5-b)
 return b-1 if not a else b+4
def vec(c):return [s for s in Y if sum(c[i]for i in range(6)if s>>i&1)==1]
def quota(c):
 a=[0]*7
 for s in vec(c):a[lev(s)]+=1
 return a
ds=defaultdict(list);wvec={};source={}
for j,d,c,m in R:
 key=tuple(sorted(c[:2])+sorted(c[2:]));ds[key].append(j);source[j]=c;wvec[key]=m
K=sorted(ds);F=(1,0,1,0,0,0,0);qF=quota(F)
# The target q-weights: 3+cut, minus one cut gives other 26 native rows.
s=(p/'crossless_census.cpp').read_text().replace('int countF=1;int extra[7]={2,4,3,2,1,4,7};','int nb;int extra[7];').replace('assert(argc==3);countF=atoi(argv[2]);','assert(argc==10);nb=atoi(argv[2]);for(int j=0;j<7;j++)extra[j]=atoi(argv[3+j]);').replace('countF*extra[j]','extra[j]').replace('assert(e[0]==e[3]&&e[1]==e[2]+countF);','assert(e[3]-e[0]==extra[3]-extra[0]&&e[2]-e[1]==extra[2]-extra[1]);').replace('go(go,0,27-countF)','go(go,0,nb)')
(p/'crosscut_fixed_census.cpp').write_text(s);subprocess.run(['g++','-O3','-std=c++17',str(p/'crosscut_fixed_census.cpp'),'-o',str(p/'crosscut_fixed_census')],check=True)
res=[]
for num in range(1,4):
 for ij in combinations_with_replacement(range(len(K)),num):
  if sum(wvec[K[i]]for i in ij)>52:continue
  q=[x+sum(quota(K[i])[j]for i in ij)for j,x in enumerate(qF)]
  g=q[3]-q[0];b=q[2]-q[1]
  if g<0 and -g*10>23 or max(-10*g,g,0)+max(-2*b,b,0)>23:continue
  fid=len(res);path=p/f'cut-unit-f{fid}-orbits.txt';z=subprocess.check_output([str(p/'crosscut_fixed_census'),str(path),str(26-num),*map(str,q)],text=True)
  c=[l.split()for l in path.read_text().splitlines()if l.startswith('N')];e=sorted(set(tuple(map(int,z[11:]))for z in c))
  caps=(max([int(a[1])for a in c]or[0]),max([int(a[2])+int(a[7])for a in c]or[0]))
  if num==1:RR=[(j,)for j in ds[K[ij[0]]]]
  elif num==2:
   a,b=(ds[K[i]]for i in ij);RR=[(i,j)for i in a for j in b if ij[0]!=ij[1]or i<=j]
  else:raise AssertionError('three each have imbalance cost >=2')
  (p/f'cut-unit-f{fid}-specials.txt').write_text('\n'.join(' '.join(map(str,z))for z in RR)+'\n')
  res.append((ij,len(c),len(e),len(RR),caps))
  print('family',fid,'shapes',ij,'source sizes',len(RR),'count vectors',len(c),'profiles',len(e),'caps',caps,flush=True)
(p/'cut-unit-families.txt').write_text('\n'.join(map(str,res))+'\n')
