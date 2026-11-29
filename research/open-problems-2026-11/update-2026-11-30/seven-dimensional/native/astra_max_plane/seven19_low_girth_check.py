"""Privileged one-low-row branches, all other rows must be unit. Nonnegative native integer point price, or exact branch if it survives. No solver NO accepted."""
from pathlib import Path
from itertools import combinations
import numpy as np,json,sys,warnings
from scipy.optimize import linprog
from seven_fixed_unit_fiber import make,cut,Q
from seven19_graph_transfer import forbidden_fold
warnings.filterwarnings('ignore');E=list(combinations(range(8),2))
def main(g,inp,out):
 H,A=make(5040);folds=forbidden_fold(g);mask=[sum(1<<s for s,x in enumerate(h,1)if x)for h in A.T];K=[i for i,z in enumerate(mask)if all(z&f for f in folds)];U=A[:,K];fil=[];ed=[i for i in range(28)if g>>i&1];t=18-len(ed);cert=[]
 for l in Path(inp).read_text().splitlines():
  d,*a=map(int,l.split());h=Q@a==d;m=sum(1<<s for s,x in enumerate(h,1)if x)
  if not all(m&f for f in folds):cert.append({'v':[d,*a],'fold':str(next(x for x in folds if not m&x))});continue
  r=np.maximum(0,7-cut[:,ed].sum(axis=1)-h);J=np.arange(U.shape[1]);p=[];complete=False
  for j in range(20):
   z=linprog(-r.astype(float),A_ub=U[:,J].T,b_ub=np.ones(len(J)),bounds=(0,1),options=dict(threads=1));y=np.rint(z.x*10**6).astype(np.int64);v=y@U[:,J];M=int(max(v));D=int(y@r);p.append(y.tolist())
   if D>t*M:complete=True;break
   jj=J[v>=D-(t-1)*M]; 
   if len(jj)==len(J):break
   J=jj
  cert.append(dict(v=[d,*a],y=p,done=complete,live=len(J)))
 print(g,len(K),[(q.get('done','fold'),q.get('live',0))for q in cert],flush=True);Path(out).write_text(json.dumps(cert,separators=(',',':')))
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2],sys.argv[3])
