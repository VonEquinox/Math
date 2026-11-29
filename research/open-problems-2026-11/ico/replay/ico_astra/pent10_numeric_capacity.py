"""Quantitative lower bounds over a punctured nonnegative height cone. All outside signs computed over Q(phi), dyadic cell caps rounded up; all dual weights rounded to integers, and every rectangle max is recomputed exactly as an integer. Solver does not prove infeasibility on its own. Any width-ten true height admits one common gamma-face rectangle AND this separate per-cell bound."""
from pent10_gamma_puncture import *
from pathlib import Path
import tempfile,random,subprocess,sys,os
Ndir=O/'numeric';Ndir.mkdir(exist_ok=True);rt=Ndir/'ceil_ratio4096.dat'
def pre():
 from construct_ico import add,neg,sub,mul,sign,O,fl
 from gamma_fast_verify import SS
 S=4096
 with rt.open('w')as f:
  for i in range(32):
   for l in range(32):
    q=[]
    for j in range(30):
     x,y=SS[i][j],SS[l][j]
     if x==O or y==O:q.append(0);continue
     a=int(S*fl(y)/fl(x));v=lambda a:sign(sub(mul(x,(a,0)),mul(y,(S,0))))
     while v(a)<0:a+=1
     while v(a-1)>=0:a-=1
     assert v(a)>=0 and v(a-1)<0;q.append(a)
    print(*q,file=f)
 subprocess.run(['g++','-O3','-std=c++17',h/'pent10_numeric_capacity.cpp','-o','/tmp/ico_punc9/numCap'],check=True)
 print('PASS exactly upper-rounded true Q(phi) ratios at scale 4096; fresh binary.',flush=True)
def build(d,path,rev=0):
 import numpy as np
 H=[r for j,r in enumerate(A)if j not in (*D0,*d)];inp=' '.join(map(str,[len(H),*(v for r in H for v in r)]))+'\n';z=subprocess.run(['/tmp/ico_gdd_coords'],input=inp,text=True,check=True,capture_output=True);nr,mx,t,*nums=map(int,z.stdout.split());assert len(nums)==33*nr;L=[(nums[i],nums[i+1:i+33])for i in range(0,len(nums),33)];assert len(set(r for r,_ in L))==len(L);assert(1,[1]+[0]*31)in L
 L=[(r,a) for r,a in L if r!=1];assert all(not(r&1)for r,a in L)and all(sum((1<<i)for i,x in enumerate(a)if x)==r for r,a in L)
 Y,n=catalog(d,bool(rev));assert n==len(L)
 c=subprocess.run(['/tmp/ico_punc9/numCap',rt,path],input='\n'.join([str(len(keep)),*[' '.join(map(str,E[p]))for p in keep],str(len(L)),*[' '.join(map(str,[r,*a]))for r,a in L],str(len(Y)),*[' '.join(map(str,[r,c]))for r,c in Y]])+'\n',text=True,check=True,capture_output=True);assert 'PASS'in c.stdout
 return np.fromfile(path,dtype=np.uint16).reshape(len(Y),len(keep)),len(L),c.stdout.strip()
def go(d,rev=False):
 import numpy as np
 from scipy.sparse import csc_matrix
 from scipy.optimize import linprog
 d=tuple(sorted(d));p=Ndir/('_'.join(map(str,d))+'.json')
 with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as t:
  H,nr,msg=build(d,Path(t)/'coeff',rev);assert np.all(np.max(H,axis=0)==4096)
  if p.exists():v=json.loads(p.read_text());w=v['w']
  else:
   # Primal fractional box cover: duplicate identical quota rows impose the same cell obligation.
   # H shape rectangles by cells. LP cells with identical columns can share one dual weight.
   _,ii=np.unique(H.T,axis=0,return_index=True);Hq=H[:,ii].astype(float)/4096
   r=linprog(np.ones(len(H)),A_ub=-csc_matrix(Hq.T),b_ub=-np.ones(len(ii)),bounds=(0,None),method='highs',options={'threads':1});assert r.success
   w=[(int(ii[i]),int(round(float(x)*10**6)))for i,x in enumerate(-r.ineqlin.marginals)if round(float(x)*10**6)>0]
  wv=np.zeros(len(keep),dtype=np.int64);assert len({i for i,x in w})==len(w);assert all(0<=i<len(keep)and x>0 for i,x in w)
  for i,x in w:wv[i]=x
  assert sum(x for i,x in w)*4096<2**62
  # np matrix integer multiply, upper bounds per true label, NOT an upper bound per independent rectangle incidence count.
  val=H@wv;mx=int(max(val));q=F(4096*sum(x for i,x in w),mx);v={'w':w,'den':4096,'cap':mx,'q':str(q),'rects':len(H),'rays':nr};assert not p.exists()or json.loads(p.read_text())==json.loads(json.dumps(v));p.write_text(json.dumps(v,separators=(',',':'))+'\n')
  print('NUMERIC',len(d),'_'.join(map(str,d)),'score',float(q),'cert',q,'BOUND' if q>10 else'OPEN',msg,flush=True);return q
def sample(n,k,ct):
 r=random.Random(133879+n+172*k)
 for j in range(ct):go(tuple(sorted(r.sample(sorted(ground),n))))
if __name__=='__main__':
 if sys.argv[1]=='--prep':pre()
 elif sys.argv[1]=='--sample':sample(*map(int,sys.argv[2:]))
 else:go(tuple(map(int,sys.argv[1:])))
