"""Record and independently verify all integer UNSAT cores from WIDTH11-ONLY source subgrid capacities. Every reported row is re-read as an actual set of native circuit cells on some independently certified axis; all binary branches independently checked."""
from pathlib import Path
import inspect
import certified_shared_mark_cores as q
from collections import Counter
h=Path(__file__).resolve().parent
def cap2(p,q0):
 if p>q0:p,q0=q0,p
 return min(q.cap(p,q0),24 if p+q0<=13 else 25 if p+q0<=14 else 30,25 if p<=3 and q0<=12 or p==4 and q0<=11 or p<8 and q0<8 else 30)
def main():
 a=[list(map(int,l.split()))for f in h.glob('eight_global_nested_capacity_?.dat')for l in f.open()];assert len(a)==2880 and len({r[0]for r in a})==2880;n=sum(r[2]==0 for r in a)
 sg=inspect.getsource(q.go).replace('eight_native_common_marks_?.dat','eight_global_nested_capacity_?.dat').replace('==4313','==2880').replace('len(ids)==428',f'len(ids)=={n}').replace("src=(h/'eight_shared_native_mark_cuts.cpp').read_text()","src=(h/'eight_shared_native_mark_cuts.cpp').read_text().replace('if(p==1)ans=min(ans,q);','if(t<=14)ans=min(ans,25);if(t<=13)ans=min(ans,24);if(p<=3&&q<=12||p==4&&q<=11||p<8&&q<8)ans=min(ans,25);if(p==1)ans=min(ans,q);')").replace("'10000','11'","'10000','12'").replace('eight_shared_mark_cores.dat','eight_nested_numeric_cores.dat')
 ns={};exec(sg,q.__dict__,ns);ns['go']();R={}
 for j,i,k,*_ in a:R.setdefault(i,[]).append(k)
 dead={i for i,L in R.items()if not any(L)}
 v=inspect.getsource(q.verify).replace('eight_shared_mark_cores.dat','eight_nested_numeric_cores.dat').replace('len(C)==428 and len(dead)==89',f'len(C)=={n} and len(dead)=={len(dead)}').replace('eight_shared_mark_fully_excluded_ids.dat','eight_nested_numeric_dead.dat');ns={};exec(v,dict(q.__dict__,cap=cap2),ns);ns['verify']();print('PASS all full true-width11 numeric nested eliminations',len(dead),'signed',n,flush=True)
if __name__=='__main__':main()
