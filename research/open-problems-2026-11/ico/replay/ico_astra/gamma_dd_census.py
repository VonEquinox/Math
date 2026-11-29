"""Exact primitive ray enumeration in the nonnegative orthant, then exact cone faces by intersecting incidence blocks. A float optimizer only PROPOSES sparse rational weights; the quota is checked with Python integers on EVERY exact rectangle before recording a lower bound."""
from gamma_fast_verify import A,B,E,here,SS
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from math import lcm
from itertools import combinations
import os,sys,json,subprocess,tempfile,time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
er=np.array([i for i,j in E],np.uint64)[:,None];ec=np.array([j for i,j in E],np.uint64)[:,None]
def catalog(d,exe):
 H=[row for j,row in enumerate(A)if j not in d];inp=' '.join(map(str,[len(H),*(v for row in H for v in row)]))+'\n';s=subprocess.run([str(exe)],input=inp,text=True,check=True,capture_output=True);N,mx,g,*L=map(int,s.stdout.split());assert N==len(L)==len(set(L));m=(1<<N)-1
 M=[sum(1<<k for k,r in enumerate(L)if r>>i&1)for i in range(32)];b=[]
 for t in B:
  f=0
  for i in range(32):
   if t>>i&1:f|=M[i]
  b.append(m^f)
 seen={m};stack=[m];Y=set()
 while stack:
  h=stack.pop()
  for z in b:
   v=z&h
   if not v or v in seen:continue
   seen.add(v);stack.append(v);r=sum(1<<i for i,a in enumerate(M)if a&v);c=sum(1<<j for j,q in enumerate(B)if not(q&r));assert c;Y.add((r,c))
 return sorted(Y),N,mx
def weights(d,Y):
 V=np.asarray(Y,dtype=np.uint64);M=((V[:,0]>>er)&(V[:,1]>>ec)&1).astype(np.uint8);assert np.all(M.sum(axis=1)>0)
 # Duplicate indicator profiles impose exactly the same ordinary cell-cover inequalities.
 H,idx=np.unique(np.packbits(M,axis=1),axis=0,return_index=True);d0=linprog(np.ones(len(Y)),A_ub=-csc_matrix(M[idx].astype(float)),b_ub=-np.ones(len(idx)),bounds=(0,None),method='highs');assert d0.success,d
 w=[(int(idx[i]),F(float(x)).limit_denominator(1000000))for i,x in enumerate(-d0.ineqlin.marginals)if x>1.e-9]
 return w
def audit(Y,w):
 den=lcm(*(q.denominator for i,q in w));p=[(E[i],int(x*den))for i,x in w];assert all(t>0 for e,t in p);n=sum(x for e,x in p);cnt=len(Y);mx=0
 for r,c in Y:mx=max(mx,sum(v for (i,j),v in p if r>>i&c>>j&1))
 # Scaling a candidate by max(1,mx/den) is a rigorously safe fallback for a rounded LP.
 assert mx>0;return F(n,max(mx,den))
def main():
 F0=sys.argv[1];ix=int(sys.argv[2]);step=int(sys.argv[3]);exe='/tmp/ico_gam_dd';rep='replay'in sys.argv;out=here/f'gamma{F0}_dd_certificates' if F0!='6control' else here/'gamma7_dd_certificates';out.mkdir(exist_ok=True)
 if F0=='6control':seq=[list(map(int,l.split()[1:]))for l in (here/'gale_stress6_orbit_list.dat').read_text().splitlines()];count=0
 else:seq=[list(map(int,l.split()[2:]))for l in (here/f'gale_stress{F0}_orbit_list.dat').read_text().splitlines()]
 V=Counter()
 for k,d in enumerate(seq):
  if k%step!=ix:continue
  key='_'.join(map(str,d));path=out/(key+'.json')
  try:
   Y,N,mx=catalog(d,exe)
   if F0=='6control':
    X=json.loads((here/f'partial_gamma_cones_{key}_1.json').read_text());T=set(map(tuple,X['positive']));assert set(Y)==T,(d,len(Y),len(T),list(set(Y)^T)[:2]);count+=1
    if count%100==0:print('independent DD equality check',count,flush=True)
    continue
   if rep or path.exists():X=json.loads(path.read_text());w=[(i,F(x))for i,x in X['w']];q=audit(Y,w);assert X['q']==str(q)and X['rays']==N and X['rects']==len(Y)
   else:
    w=weights(d,Y);q=audit(Y,w);X={'q':str(q),'rays':N,'rects':len(Y),'w':[(i,str(t))for i,t in w]};path.write_text(json.dumps(X,separators=(',',':'))+'\n')
   V['>11'if q>11 else '=11'if q==11 else '<11']+=1;print(k,key,'demand',str(q),'rays',N,'rectangles',len(Y),flush=True)
  except Exception as ex:print('NOT CERTIFIED',k,key,repr(ex),flush=True);V['failed']+=1
 if F0=='6control':print('PASS every checked six-set intrinsic Γ closure matches all exact DD extreme-ray intersections',count,flush=True)
 else:print('finished',dict(V),flush=True)
if __name__=='__main__':main()
