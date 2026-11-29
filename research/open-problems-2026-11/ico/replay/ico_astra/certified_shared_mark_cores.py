"""Emit small verifiable UNSAT cores for actual native representative choices; verify each individual capacity row directly by counting distinct contracted sources in the literal cells, NOT using the separator that generated it. Independent Python integer branching validates every stored core."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from tempfile import TemporaryDirectory
import subprocess
h=Path(__file__).resolve().parent
def cap(p,q):
 if p>q:p,q=q,p
 s=p+q;v=min(p*q,s*s//4 if s<=8 else 2*s if s<=13 else 26 if s<=16 else min(30,s+10))
 if p==1:v=min(v,q)
 if p==2:v=min(v,max(min(2*q,26),min(q,30)))
 if p==3:v=min(v,[0,3,6,9,12,14,16,17,18,20,22,24,24,26][q]if q<=13 else 26 if q<=20 else 27 if q<=27 else min(q,30))
 P={27:[(1,27),(3,21),(4,13),(7,10),(8,9)],28:[(1,28),(4,20),(6,14),(7,11),(8,10),(9,9)],29:[(1,29),(9,10)],30:[(1,30),(10,10)]}
 for n,L in P.items():
  if all(p<a or q<b for a,b in L):v=min(v,n-1)
 return v
def go():
 allres=[list(map(int,l.split()))for f in sorted(h.glob('eight_native_common_marks_?.dat'))for l in f.open()];assert len(allres)==4313 and len({z[0]for z in allres})==4313;ids=sorted(r[0]for r in allres if r[2]==0);assert len(ids)==428
 src=(h/'eight_shared_native_mark_cuts.cpp').read_text().replace('long long nodes=0,','set<int>reasons;long long nodes=0,').replace('for(auto z:rr){U s=z.q&yes','for(auto &z:rr){U s=z.q&yes').replace('if(used>z.h||av<z.l)return 0;if(used==z.h)no|=x;if(av==z.l)yes|=x;','if(used>z.h||av<z.l){reasons.insert(&z-rr.data());return 0;}if(used==z.h&&x)no|=x,reasons.insert(&z-rr.data());if(av==z.l&&x)yes|=x,reasons.insert(&z-rr.data());').replace('if(ord%cnt!=start)continue;Solver','static const set<int>want={'+','.join(map(str,ids))+'};if(!want.count(ord))continue;Solver').replace('nodes=0;state=ind','nodes=0;reasons.clear();state=ind').replace('bs=nodes;break;','bs=nodes;if(!state){cout<<"CORE "<<ord<<" "<<id<<" "<<reasons.size();for(int ix:reasons)cout<<" "<<r[ix].q<<" "<<r[ix].l<<" "<<r[ix].h;cout<<endl;}break;')
 with TemporaryDirectory()as td:
  t=Path(td);cpp=t/'core.cpp';exe=t/'core';cpp.write_text(src);subprocess.run(['g++','-O3','-std=c++17',cpp,'-l:libz3.so.4','-o',exe],check=True)
  with(h/'eight_native_circuit_grid.dat').open()as fi,(h/'eight_shared_mark_cores.dat').open('w')as fo:subprocess.run([exe,'0','1','10000','11'],stdin=fi,stdout=fo,check=True)
def isunsat(n,r):
 full=(1<<n)-1
 def dfs(p,z):
  while True:
   q0=p,z
   for m,l,u in reversed(r):
    k=(m&p).bit_count();a=(m&~z).bit_count()
    if k>u or a<l:return True
    if a==l:p|=m&~z
    if k==u:z|=m&~p
    if p&z:return True
   if q0==(p,z):break
  left=full&~(p|z)
  if not left:return False
  bit=1<<(left.bit_length()-1);return dfs(p,z|bit)and dfs(p|bit,z)
 return dfs(0,0)
def verify():
 ft=(h/'eight_shared_mark_cores.dat').read_text().splitlines();C={int(t[1]):list(map(int,t[3:]))for l in ft if(t:=l.split())and t[0]=='CORE'};stats=Counter();nall=0;ids=set();invalid=Counter();sol=defaultdict(list)
 it=iter((h/'eight_native_circuit_grid.dat').open())
 for o,x in enumerate(it):
  v=list(map(int,x.split()));i,n=v[:2];all0=(1<<n)-1;sh=sum(1<<j for j,e in enumerate(v[2:])if e.bit_count()<=3);ax=[]
  for _ in range(8):
   t=list(map(int,next(it).split()));ax.append(list(zip(t[3::2],t[4::2])))
  sol[i].append(o in C)
  if o not in C:continue
  c=C[o];nr=c[0];r=list(zip(c[1::3],c[2::3],c[3::3]));assert len(r)==nr;stats[nr]+=1
  for m,l,u in r:
   if (m,l,u)in[(all0,30,30),(sh,10,sh.bit_count())]:continue
   if l>0:assert u==m.bit_count();m=all0^m;u=30-l
   ok=False
   for a in ax:
    pairs=[p for j,p in enumerate(a)if m>>j&1]
    if not any(x<0 for x,y in pairs)and cap(len({x for x,y in pairs}),len({y for x,y in pairs}))<=u:ok=True;break
   assert ok,(o,i,m,l,u)
  assert isunsat(n,[(all0,30,30),(sh,10,sh.bit_count())]+r),(o,i,r)
 dead={i for i,k in sol.items()if all(k)};assert len(C)==428 and len(dead)==89;(h/'eight_shared_mark_fully_excluded_ids.dat').write_text(' '.join(map(str,sorted(dead)))+'\n');print('PASS independently certified all',len(C),'infeasible signed 30-mark records, all 8 common graphs, reconstructed physical capacity bounds and Python complete Boolean DFS; all-orientation excluded dictionaries',len(dead),'max core size',max(stats),'<=x core sizes',sorted(stats.items()),flush=True)
if __name__=='__main__':go();verify()
