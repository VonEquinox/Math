"""h=2, all original-unit planes and all seven singleton points exactly 11. Fixed one crosscut F; classify G the other through row and r>=1 original-unit rows that miss q but are nonunit there."""
from pathlib import Path
from itertools import combinations_with_replacement,product
from collections import defaultdict,Counter
import numpy as np,subprocess,sys
p=Path(__file__).resolve().parent;o=p/'h2single';o.mkdir(exist_ok=True)
def readint(l):return list(map(int,l.split()))
Y={a[0]:tuple(a[3:])for l in(p/'pair-mitm-bil.in').read_text().splitlines()[1:63]if(a:=readint(l))};ga=(p/'fixed-cut-one.in').read_text().splitlines()[:73];F=(1,0,1,0,0,0,0)
def hit(c,s):return int(sum(c[i]for i in range(6)if s>>i&1)==1)
def lev(s):
 a=(s&3).bit_count();b=(s&~3).bit_count()
 if a==2:a=0;b=5-b
 elif a==1:b=min(b,5-b)
 return b-1 if not a else b+4
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def neg(u):return (u[0],sum((-((u[1]>>(4*i))&15)%5)<<(4*i)for i in range(6)),(-u[2])%12,-u[3],-u[4])
def wt(s):return (0,10,2,1)[min(s.bit_count(),7-s.bit_count())]
U=defaultdict(list);R=defaultdict(list);native=[];sg=[];coefs=[];cost={};quota={}
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(j)for j in range(7));vec=[hit(c,s)for s in range(64)];co=60-sum(wt(s^3)*v for s,v in enumerate(vec));C=tuple(sorted(c[:2])+sorted(c[2:]));i=len(native)
 if not vec[3] and co==0:continue
 if c==F:continue
 g=(0,0,0,0,0);q=[0]*7
 for s,y in Y.items():
  if vec[s]:g=add(g,y);q[lev(s)]+=1
 (U if vec[3]else R)[C].append(i);sg.append(g);native.append(vec);coefs.append(c);cost[C]=co;quota[C]=q
assert len(U)==5 and len(R)==14;Fq=[0]*7
for s in Y:Fq[lev(s)]+=hit(F,s)
src=np.array(native,dtype=np.int16);base=np.array([11-hit(F,s)if s in Y else 0 for s in range(64)],np.int16);src[:,0]=src[:,3]=0
(o/'rows.txt').write_text('\n'.join(map(str,coefs))+'\n');Rk=sorted(R);families=[];partlist=[]
for kii,(K,G)in enumerate(sorted(U.items())):
 for n in range(1,4):
  for ix in combinations_with_replacement(range(len(Rk)),n):
   Sh=[K]+[Rk[j]for j in ix];q=[x+sum(quota[k][j]for k in Sh)for j,x in enumerate(Fq)]
   g=q[3]-q[0];b=q[2]-q[1];m=52-sum(cost[s]for s in Sh)
   if m<0 or not any(e0+g>=0 and e0+g+max(b,-2*b,0)<=11 for e0 in(0,1)):continue
   fid=len(families);pref=o/f'f{fid}';cf=Path(str(pref)+'-orbits.txt')
   subprocess.run([str(p/'crosscut_fixed_census'),str(cf),str(25-n),*map(str,q)],check=True,stdout=subprocess.DEVNULL);ls=cf.read_text().splitlines();ls=[l for l in ls if not l.startswith('N')or(int(l.split()[11])+int(l.split()[15])==1)];cf.write_text('\n'.join(ls)+'\n')
   L=[l.split()for l in ls if l.startswith('N')];E=sorted(set(tuple(map(int,a[11:]))for a in L));caps=(max([int(a[1])for a in L]or[0]),max([int(a[2])+int(a[7])for a in L]or[0]));assert caps[0]<=3 and caps[1]<=6 and len(E)<=53
   groups=Counter(ix);Rchoices=list(product(*(list(combinations_with_replacement(R[Rk[j]],z))for j,z in groups.items())));opt=len(G)*len(Rchoices);families.append((kii,ix,len(L),len(E),opt,caps));print(fid,kii,ix,'macro',len(L),'buckets',len(E),'virtual',opt,'caps',caps,flush=True)
   if not E:continue
   with Path(str(pref)+'-mitm.in').open('w')as fi,Path(str(pref)+'-normal.in').open('w')as fo,Path(str(pref)+'-specials.txt').open('w')as fm:
    fi.write('\n'.join(ga)+'\n');print(opt,g,b,file=fi);print(opt,25-n,file=fo)
    for jj in G:
     for cc in Rchoices:
      cells=[jj]+[i for h in cc for i in h];g0=(0,0,0,0,0)
      for i in cells:g0=add(g0,sg[i])
      print(*neg(g0),file=fi);print(*cells,file=fm);print(*(base-src[cells].sum(axis=0)),file=fo)
    print(len(E),file=fi)
    for e in E:print(*e,file=fi)
   partlist.append((len(E)*opt,fid))
(o/'families.txt').write_text('\n'.join(map(str,families))+'\n');(o/'jobs.txt').write_text(' '.join(str(fid)for _,fid in sorted(partlist))+'\n')
