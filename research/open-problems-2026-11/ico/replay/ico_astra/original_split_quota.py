"""Branch a common *row-height vector* across distinct native columns. Explicit uncoupled quantitative fractional upper bound vs a universal genuine lower bound on the same candidate failure mask. Exact integer re-evaluation, no solver-feasibility flag used for the strict conclusion."""
from original_eleven_cellcaps import *
import numpy as np,gzip
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
spl=D/'shared';spl.mkdir(exist_ok=True)
def gen(m,dep):
 old=json.load((loc/f'{m}.json').open());Y,nr=faces(m);Y=[(r,c) for r,c in Y if r.bit_count()>=2 and c.bit_count()>=2];X=[v for j,v in enumerate(A)if not(m>>j&1)];p=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],text=True,input=' '.join(map(str,[len(X),*(x for r in X for x in r)]))+'\n',check=True,capture_output=True);nr2,p,t,*ls=map(int,p.stdout.split());assert nr2==nr;L=[ls[s:s+33]for s in range(0,len(ls),33)]
 W=dict(old['numeric']['w'])
 inp='\n'.join([str(len(E)),*['%s %s %s'%(*e,W.get(i,0))for i,e in enumerate(E)],str(len(L)),*[' '.join(map(str,a))for a in L],str(len(Y)),*['%s %s'%a for a in Y]])+'\n'
 with tempfile.TemporaryDirectory(dir='/tmp')as td:
  td=Path(td);exe=td/'s';subprocess.run(['g++','-std=c++17','-O2',h/'pent10_split_capacity.cpp','-o',exe],check=True)
  res={}
  for dep0 in [0,dep]:
   cp=td/'coef';tr=spl/f'{m}_d{dep0}.tree';out=subprocess.run([exe,rat,cp,tr,str(dep0)],input=inp,check=True,text=True,capture_output=True);print(m,dep0,out.stdout.strip(),flush=True);mat=np.fromfile(cp,dtype=np.uint16).reshape(-1,len(E));assert mat.shape[1]==840
   b=csc_matrix(mat,dtype=np.float64)/4096.;z=linprog(-np.ones(len(E)),A_ub=b,b_ub=np.ones(len(mat)),bounds=(0,None),method='highs-ds',options={'threads':1});assert z.success
   iw=np.rint(np.maximum(z.x,0)*1e7).astype(np.int64);mw=int(max(mat@iw));qw=F(int(iw.sum())*4096,mw)
   iy=np.ceil(np.maximum(-z.ineqlin.marginals,0)*1e7).astype(np.int64);mc=int(min(mat.T@iy));qy=F(int(iy.sum())*4096,mc)
   res[dep0]=dict(dual=str(qw),w=[(int(i),int(iw[i]))for i in np.flatnonzero(iw)],max=mw,primal=str(qy),y=[(int(i),int(iy[i]))for i in np.flatnonzero(iy)],min=mc,nf=len(mat))
   (spl/f'{m}.json').write_text(json.dumps(res,separators=(',',':'))+'\n');print(m,dep0,'expanded-quota',len(mat),'duallower',qw,float(qw),'uncoupledprimal',qy,float(qy),'strict?',qy<11,qw>11,flush=True)
if __name__=='__main__':gen(*map(int,sys.argv[1:]))
