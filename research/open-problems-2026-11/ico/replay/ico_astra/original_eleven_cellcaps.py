"""Cell-value and strong two-shore Hall necessity on a genuine full unpunctured eleven-failure support. The unknown true component is a single height from the D-dependent cone. Largest possible row/column rectangles are supersets only. For each actual column, its coefficient common to all rows bounds normalized shares. No numerical LP score is a certificate without exact integer maximum over every allowed face."""
from original_eleven_cone_game import *
from fractions import Fraction as F
import tempfile
Q=4096;loc=D/'cellcaps';loc.mkdir(exist_ok=True);rat=h/'pent10_fivefour/numeric/ceil_ratio4096.dat'
def calc(m):
 import numpy as np
 from scipy.optimize import linprog
 from scipy.sparse import csc_matrix
 Y,nr=faces(m);Y=[(r,c)for r,c in Y if r.bit_count()>=2 and c.bit_count()>=2];X=[v for j,v in enumerate(A)if not(m>>j&1)];p=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],text=True,input=' '.join(map(str,[len(X),*(x for r in X for x in r)]))+'\n',capture_output=True,check=True);nr2,pk,cnt,*ss=map(int,p.stdout.split());assert nr2==nr and len(ss)==33*nr;ls=[ss[i:i+33]for i in range(0,len(ss),33)];st='\n'.join([str(len(E)),*['%s %s'%a for a in E],str(nr),*[' '.join(map(str,r))for r in ls],str(len(Y)),*['%s %s'%a for a in Y]])+'\n';q=loc/f'{m}.json'
 with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as t:
  b=Path(t)/'h';pp=subprocess.run(['/tmp/ico9sixpure/elevenNum',rat,b],input=st,text=True,capture_output=True,check=True);H=np.fromfile(b,dtype=np.uint16).reshape(len(Y),len(E));S=H>0;I=np.flatnonzero(np.amax(H,axis=0)<4096)
  # Return a rigorous share test even when a single weakly reached cell suffices.
  res={}
  for name,K,scale in [('binary',S,1),('numeric',H,Q)]:
   A0=K.astype(float)/scale;z=linprog(-np.ones(len(E)),A_ub=csc_matrix(A0),b_ub=np.ones(len(Y)),bounds=(0,1),method='highs-ds',options={'threads':1});assert z.success
   w=[(i,round(float(x)*1e7))for i,x in enumerate(z.x)if round(float(x)*1e7)>0];tgt=np.zeros(len(E),dtype=np.int64)
   for i,x in w:tgt[i]=x
   mx=int(max(K@tgt));tot=sum(x for i,x in w);score=F(scale*tot,mx)
   # A binary primal upper score is recorded only when a rounded viable positive rectangle mass covers every one of 840 native cells.
   pr=None
   if name=='binary':
    sol=-z.ineqlin.marginals;v=np.ceil(np.maximum(sol,0)*1e7).astype(np.int64);cov=int(min(K.T@v))
    if cov>0:pr=dict(q=str(F(int(v.sum()),cov)),w=[(int(i),int(v[i]))for i in np.flatnonzero(v)],den=cov)
   res[name]=dict(q=str(score),w=w,mx=mx,pr=pr)
  q.write_text(json.dumps(res,separators=(',',':'))+'\n');print('FULL_QUOTA',m,nr,len(Y),res['binary']['q'],float(F(res['binary']['q'])),'primal',res['binary']['pr']['q']if res['binary']['pr']else'-','value',res['numeric']['q'],float(F(res['numeric']['q'])),'STRICT'if F(res['numeric']['q'])>11 else'OPEN',flush=True)
def batch(pc,n):
 C=[int(v.split()[1])for f in sorted(D.glob(f'game{pc}_*.log'))for v in f.open()if v.startswith('MISS ')];C=list(dict.fromkeys(C))
 for m in C[:n]:
  if not(loc/f'{m}.json').exists():calc(m)
if __name__=='__main__':
 if sys.argv[1]=='prep':
  for s,t in [('original_gamma_rays_coords.cpp','elevenCoords'),('pent10_numeric_capacity.cpp','elevenNum')]:subprocess.run(['g++','-O2',h/s,'-o',Path('/tmp/ico9sixpure')/t],check=True)
 elif sys.argv[1]=='batch':batch(*map(int,sys.argv[2:]))
 else:calc(int(sys.argv[1]))
