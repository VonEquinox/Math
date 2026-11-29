"""Independent integer audit of original-surface shape support for the rank-one 6D four-failure tier. --joint regenerates every joint face via an independent inequality-incidence RANK H->V oracle. The unrestricted, all-dimensional extension complexity is not decided."""
from polar_coplanar_four_cones import sqshape
import polar_rankone_four_line_cones as tree
from polar_rankone_four_line import prlist,shape,S,O,pre,ref,ker,neg,sub,div,diff,F,fs,reps,sign
from polar_dd_audit import dd
from polar_four_tree_external import csr_matrix,np
from verify_polar_rankone_six import h,run
from pathlib import Path
import subprocess,json,sys,tempfile,os
from itertools import combinations
from collections import Counter
D0=(0,2,4,6);D1=(0,2,8,12)
def audited(D,raw,s,Y):
 f='polar_four_tree_coverage_'+'_'.join(map(str,D))+(f'_s{s}' if D==D0 else '')+'.json';X=json.loads((h/f).read_text());E=[(i,j)for i in range(30)for j in range(32)if j not in D and S[i][j]!=O];assert E==list(map(tuple,X['cells']))
 n=len(E);full=(1<<n)-1
 def rect(r,c):return sum(1<<k for k,(i,j)in enumerate(E)if (r>>i)&(c>>j)&1)
 allw=[]
 for u in raw:
  if u.get('s',5)!=s:continue
  for key,yy in u.get('face_tuples',[]):
   a=0
   for r,c in yy:a|=rect(r,c)
   allw.append(a)
 mx=sorted(set(allw),key=int.bit_count,reverse=True);want=[]
 for a in mx:
  if all(a&~z for z in want):want.append(a)
 orig=list(map(int,X['worst']));assert set(orig)==set(want)and len(allw)==X['all'];q=len(orig);valid=set();R=sorted({rect(*rr)for rr in Y}-{0});row=[];col=[]
 for a,g in enumerate(R):
  while g:x=g&-g;row.append(a);col.append(x.bit_length()-1);g-=x
 A=csr_matrix((np.ones(len(row),dtype=np.int64),(row,col)),shape=(len(R),n));minimum=None
 for w,cap,pas in X['proofs']:
  assert all(type(v)==int and 0<=v<=10**9 for v in w)and len(w)==n;assert int((A@np.array(w,dtype=np.int64)).max())==cap and cap>0
  for k in pas:
   a=full^orig[k];tot=sum(w[i]for i in range(n)if a>>i&1);assert tot>(11-s)*cap;valid.add(k);v=tot/cap;minimum=v if minimum is None else min(minimum,v)
 assert valid==set(range(q));print('PASS',D,s,'marked slots; all',len(allw),'joint height faces dominated by',q,'maximal traces. Minimum certified exterior demand ratio',round(minimum,5),'>',11-s,flush=True)
 return len(allw),q
def sig(r):return r['p'],r['possible'],r['dim'],r['rays'],frozenset(tuple(map(tuple,rows))for _,rows in r.get('face_tuples',[]))
def partial_coplanar():
 D=D1;run([sys.executable,'verify_polar_value_capacity.py',*D,'replay','table'])
 with tempfile.TemporaryDirectory(prefix='ico_polar_drop')as t:
  t=Path(t);x=t/'x';run([sys.executable,'polar_capacity_coverage.py',x,*D])
  for a,node in [('polar_subfamily_charge',650478),('polar_family_flow',473674)]:
   e=t/a;run(['g++','-O3','-std=c++17',a+'.cpp','-o',e]);o=run([e,0],input=x.read_text(),text=True,capture_output=True).stdout;ls=o.splitlines()[-1];assert ls.startswith('NONE ')and f'branches {node} 'in ls;print('PASS global alternate coplanar orbit',D,ls,flush=True)
def main():
 run(['g++','-O3','-std=c++17','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd']);run(['g++','-O3','-std=c++17','polar_gamma_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_rank_d4']);run(['g++','-O3','-std=c++17','golden_inequality_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_golden_jointdd'])
 if '--prerequisites'in sys.argv:
  for f in ['verify_polar_rankone_five.py','verify_polar_balanced_twelve.py']:run([sys.executable,f])
 run([sys.executable,'polar_rankone_plane.py',4])
 with tempfile.TemporaryDirectory(prefix='ico_four_geometry')as t:
  g=Path(t)/'g';run(['g++','-O3','-std=c++17','polar_rankone_plane.cpp','-o',g]);o=run([g],input=(h/'polar_rankone_4.dat').read_text(),capture_output=True,text=True).stdout;assert o==(h/'polar_rankone_4.log').read_text();print(o.splitlines()[-1],flush=True)
 if '--joint'in sys.argv:
  run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_joint_rank_d4']);os.environ['ICO_JOINT_DD']='/tmp/ico_joint_rank_d4'
 _,_,M,U=pre([]);ii=ref(list(zip(*U)))[0];B=[U[i]for i in ii];cnt=Counter();num=Counter()
 for D,orb in reps(4):
  pts=[tuple(div(x,F[fs[j]][1])for x in F[fs[j]][0])for j in D];aff=len(ref([diff(u,pts[0])for u in pts[1:]])[0]);P=prlist(D);assert aff==(2 if D in(D0,D1)else 3)
  raw=json.loads((h/('polar_four_tree_'+'_'.join(map(str,D))+'.json')).read_text())['profiles'];Rp={r['p']:r for r in raw};got=[];objs=Counter()
  for i,pr in enumerate(P):
   ma=max(sum(t>>j&1 for t in pr)for j in D)
   if aff==3 and(len(pr)!=5 or ma>2):continue
   if D in (D0,D1) and len(pr)>5:continue
   if D==D1:assert len(pr)==5 and ma<=2
   got.append(i);saved=Rp[i]
   if '--joint'in sys.argv:
    if D==D0 and (len(pr)!=5 or ma>2):
     x=sqshape(pr,U,M);tree.shape=lambda d,p,b:x
    else:x=True;tree.shape=shape
    if x is None:new={'p':i,'possible':False,'dim':0,'rays':0}
    else:new=tree.calc(D,i,pr,B)
    assert new is not None and sig(new)==sig(saved),(D,i)
   objs[saved['possible']]+=1
  cnt['aff'+str(aff)]+=orb;cnt['profiles'+str(aff)]+=len(got);assert set(got)==set(Rp)
  Y,N=dd(D,'/tmp/ico_polar_dd');Y2,N2=dd(D,'/tmp/ico_polar_rank_d4');assert (N,Y)==(N2,Y2);a,b=audited(D,raw,5,Y);num['faces']+=a;num['max']+=b
  print('PASS local profile completeness',D,'orbit',orb,'affine dimension',aff,'joint feasibility',dict(objs),flush=True)
 assert cnt=={'aff3':420,'aff2':75,'profiles3':49,'profiles2':17},cnt
 run([sys.executable,'polar_coplanar_last_shapes.py']);s4=json.loads((h/'polar_coplanar_last_value.json').read_text());assert s4['sum']==sum(s4['w'])==77387473 and s4['cap']==10000005 and len(s4['E'])==660
 if '--global-control' in sys.argv:partial_coplanar()
 print('PASS ALL 495 physical four-sets: every bounded six-dimensional polar 11-vertex section outer has JOINT LOCAL RESIDUAL RANK AT LEAST TWO (and at most three). Width eleven remains possible at higher residual rank or on the original shore. Shape totals',dict(num),flush=True)
if __name__=='__main__':main()
