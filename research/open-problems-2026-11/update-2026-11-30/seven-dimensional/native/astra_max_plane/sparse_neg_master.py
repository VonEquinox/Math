"""Constraint generation over finite native signed hyperplane types with exact NEGATIVE-partition separation."""
import sys,subprocess,struct,json,numpy as np,warnings
from pathlib import Path
from fractions import Fraction as F
from math import comb,lcm
from collections import Counter
from scipy.optimize import linprog
warnings.filterwarnings('ignore');N,r=map(int,sys.argv[1:3]);m=N//2;D=[comb(N,t)for t in range(1,m+1)];L=lcm(*D);H=sum(F(1,j)for j in range(1,N));P=Path(__file__).parent
def row(q):
 p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1}
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if h+a<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 y=[]
 for t in range(1,m+1):
  c=sum(s*comb(p,1+h-j)*comb(z,t-1-h)for (h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z);y.append(c)
 return y
raw=subprocess.run(['/tmp/sparshape',str(N),str(r),'2'],stdout=subprocess.PIPE,check=True).stdout;A={};i=0
while i<len(raw):
 n=struct.unpack_from('i',raw,i)[0];i+=4;q=struct.unpack_from('i'*n,raw,i);i+=4*n;a=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;A[q]=a
de=np.array(D,dtype=float)
for it in range(30):
 X=np.array(list(A.values()));s=linprog(-np.ones(m),A_ub=X,b_ub=np.ones(len(X)),options=dict(threads=1));assert s.success;y=np.rint(1e6*s.x).astype(int).tolist();W=[a*(L//b)for a,b in zip(y,D)];assert sum(map(abs,y))*L<2**127
 Z=subprocess.run(['/tmp/sparse-negdual',str(N),str(r),'top'],input=' '.join(map(str,W)),text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True);ct,M=map(int,Z.stdout.split());gap=F(sum(y)*L,M)-H;print(it,len(A),float(gap),flush=True)
 if gap>0:
  J=dict(N=N,smin=r,mode='no',weights=y,all_types=ct,maximum=str(F(M,L)),gap=str(gap));(P/'certificate_examples'/f'sparseStream_N{N}_s{r}_no.json').write_text(json.dumps(J,separators=(',',':'))+'\n');print('exact',ct,gap,flush=True);break
 for ln in Z.stderr.splitlines():
  if not ln.startswith('p '):continue
  _,sz,v,*rawq=ln.split();q=tuple(map(int,rawq));A[q]=np.array(row(q))/de
