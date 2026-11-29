"""One command audit of the nine-direction no-triple/no-double-antipode theorem and the standalone original-vertex facet-star layer. --rerun-stars independently reruns every one of the 1,137,063 omissions and compares per-source outcomes. --check-atlas requires the second raw 1146-table outputs and independently regenerates their literal sorted positive key comparison."""
from pathlib import Path
import sys,subprocess,tempfile,random
from collections import Counter
from math import comb
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];D=h/'nine_nondouble'
def summary():
 H={int(q[0]):(int(q[5]),int(q[6]))for l in(D/'reduced.dat').open()if(q:=l.split())};U=set();net=0
 for f in [*[D/f'star9_{k}.log'for k in range(2)],*[D/f'star9_high{k}.log'for k in range(3)]]:
  txt=f.read_text();assert 'PASS original true' in txt
  for a in txt.splitlines():
   q=a.split()
   if q[0]!='finished':continue
   i=int(q[1]);N,h=H[i];d=N-30;cnt=sum(comb(h,t)*comb(N-h,d-t)for t in range(min(h-11,d)+1));assert i not in U and int(q[3])==N and int(q[7])==cnt and int(q[-2])==0 and q[-1]=='NONE';U.add(i);net+=cnt
 assert U==set(range(679))and net==1137063;print('PASS native 30-representative complete restrictions over all 679 sources and 1,137,063 distinct permissible selections: no facet-star layout',flush=True)
def selftest():
 from reflection_search import fs
 F=[sum(1<<j for j in x)for x in fs];r=random.Random(7);S=set(F)
 for i in range(48):
  a=r.sample(range(30),r.choice([3,5]));S.add(sum(1<<j for j in a))
 src=(h/'original_real_facet_stars.cpp').read_text();src=src.split('int main(')[0]+'''int main(){int n;while(cin>>n){vector<M>F(n);for(M&t:F)cin>>t;cout<<ok(F,(1ull<<30)-1)<<endl;}}'''
 with tempfile.TemporaryDirectory()as tmp:
  tmp=Path(tmp);cpp=tmp/'test.cpp';e=tmp/'test';cpp.write_text(src);subprocess.run(['g++','-O1','-std=c++17',cpp,'-o',e],check=True)
  W=[F,list(S),F[1:]];ret=subprocess.run([e],input=''.join(str(len(w))+' '+' '.join(map(str,w))+'\n'for w in W),text=True,capture_output=True,check=True)
  assert ret.stdout.split()==['1','1','0'];print('PASS native positive controls exact real P, real P with 48 spurious optional faces; deleting a necessary pentagon without replacements correctly rejected',flush=True)
def rerun():
 with tempfile.TemporaryDirectory()as tmp:
  e=Path(tmp)/'stars';subprocess.run(['g++','-O3','-std=c++17',h/'original_real_facet_stars.cpp','-o',e],check=True)
  for n,mi,ma in [(2,30,32),(3,33,35)]:
   for k in range(n):
    log=D/(f'star9_{k}.log'if n==2 else f'star9_high{k}.log');r=subprocess.run([e,D/'reduced.dat',str(n),str(k),str(ma),str(mi),'-'],capture_output=True,text=True,check=True);assert r.stdout.splitlines()==log.read_text().splitlines()
 print('PASS regenerated independently every per-source native 3.5.3.5 exclusion result')
if __name__=='__main__':
 summary();selftest()
 if '--rerun-stars'in sys.argv:rerun()
 if '--check-atlas'in sys.argv:
  from verify_nine_nondouble_atlas import check
  check()
