"""One-command independent audit of all four-real-L-slot models at global polar residual rank two. Uses a second exact DD implementation for physical Γ exteriors and virtual joint height cones; rechecks all integer inequalities, not LP statuses. --full includes all earlier prerequisites."""
from polar_ranktwo_fourline_outside import data,maxim,h,dd,csr_matrix,np,reps,prlist
from verify_polar_rankone_six import run
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter
import json,tempfile,os,sys,subprocess

def main():
 if '--full'in sys.argv:
  for q in [['verify_polar_balanced15_intrinsic.py','--full'],['verify_polar_ranktwo_three.py','--prerequisites'],['verify_polar_four_trees.py','--joint']]:run([sys.executable,*q]);
 run(['g++','-O3','-std=c++17','polar_gamma_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_exc_gamma_alt']);run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_exc_joint_alt']);os.environ.update(ICO_EXCEPTIONAL_GAMMA='/tmp/ico_exc_gamma_alt',ICO_JOINT_DD='/tmp/ico_exc_joint_alt',ICO_EXCEPTIONAL_REPLAY='1')
 run([sys.executable,'polar_ranktwo_fourline_structure.py']);p=h/'polar_ranktwo_fourline_splitfaces.json';before=p.read_bytes();run([sys.executable,'polar_ranktwo_splitface.py']);assert before==p.read_bytes()
 with tempfile.TemporaryDirectory()as td:
  exe=Path(td)/'menu';run(['g++','-std=c++17','-O3','polar_rankone_plane.cpp','-o',exe]);
  for k in [4,5]:
   run([sys.executable,'polar_rankone_plane.py',k]);o=run([exe],input=(h/f'polar_rankone_{k}.dat').read_text(),text=True,capture_output=True).stdout;assert o==(h/f'polar_rankone_{k}.log').read_text();print('PASS complete original raw target assignment menu:',o.splitlines()[-1],flush=True)
 five=[]
 for K,n in reps(5):
  for ip,p in enumerate(prlist(K)):
   if len(p)!=5 or any(sum(t>>j&1 for t in p)!=2 for j in K):continue
   for l,t in enumerate(p):
    if t.bit_count()==3:five.append((K,n,ip,l,p))
 assert five==[((0,2,4,6,8),60,25,4,(5,68,80,256,273))],five
 print('PASS all 792 physical quintets, only one authentic K2,3 minus-edge marking/60 placements. Virtual slot at 0,4,8.',flush=True)
 def group(item):
  K,sz=item;E,gs,rect=data(K);x=json.loads((h/('polar_ranktwo_fourline_ext_'+'_'.join(map(str,K))+'.json')).read_text());assert [list(e)for e in E]==x['E'];Y=dd(K,'/tmp/ico_exc_gamma_alt')[0];R={rect(r,c)for r,c in Y}-{0};row=[];col=[];m=len(E)
  for i,y in enumerate(R):
   while y:t=y&-y;y-=t;row.append(i);col.append(t.bit_length()-1)
  M=csr_matrix((np.ones(len(row),dtype=np.int64),(row,col)),shape=(len(R),m));stat=Counter()
  for s,a in gs.items():
   if not a:continue
   k=next(v for v in x['cases']if v['s']==s);wm=maxim(a);assert set(wm)==set(map(int,k['worst']));left=set(range(len(wm)));need=[[i for i in range(m)if not(z>>i&1)]for z in wm];
   for zs in k['weights']:
    w=np.zeros(m,dtype=np.int64);assert all(type(b)==int and 0<=b<=10**8 for j,b in zs)
    for i,b in zs:w[i]=b
    cap=int((M@w).max());assert cap>0;left-={i for i in left if int(w[need[i]].sum())>(10-s)*cap}
   if left:assert K==(0,2,4,6)and s==4 and len(left)==2
   stat['raw']+=len(a);stat['max']+=len(wm);stat['pending']+=len(left)
  return ('four-position geometry',K,sz,dict(stat))
 items=list(reps(4));overall=Counter()
 with ThreadPoolExecutor(max_workers=3)as pp:
  for v in pp.map(group,items):print('PASS all external integer quotas',v,flush=True);overall.update(v[-1]);
 assert sum(n for d,n in items)==495 and overall['pending']==2;print('PASS all five-marked slots, only four-slot square needs its separate componentwise test; aggregate',dict(overall),flush=True)
 def fin(ci):
  i,a=ci;out=run([sys.executable,'polar_ranktwo4L_square_split.py',i,a],text=True,capture_output=True).stdout;assert 'PASS independent exact virtual split'in out;return (i,a,out.splitlines()[-1])
 with ThreadPoolExecutor(max_workers=5)as pp:
  for t in pp.map(fin,[(0,-1),(1,-1),(2,-1),(3,-1),(1,8)]):print(t,flush=True)
 print('PASS NO FOUR SOURCE SLOTS ON L. A bounded 6D eleven-vertex outer for the polar with total residual rank two has at most THREE actual source vertices on its common line. This rules out all disjoint-pair markings of two full blocks, not the original unrestricted xc.',flush=True)
if __name__=='__main__':main()
