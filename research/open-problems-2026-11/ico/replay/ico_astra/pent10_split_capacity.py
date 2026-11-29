from pent10_numeric_capacity import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
D=O/'shared_component';D.mkdir(exist_ok=True);target=(3,5,16,17,18,23,24,25,29)
def run(dep,d=target):
 d=tuple(sorted(d));k='_'.join(map(str,d));old=json.loads((Ndir/(k+'.json')).read_text());w=dict(old['w']);H=[u for j,u in enumerate(A)if j not in(*D0,*d)]
 v=subprocess.run(['/tmp/ico_gamma_values','vectors'],input=' '.join(map(str,[len(H),*(v for r in H for v in r)]))+'\n',text=True,capture_output=True,check=True);rr=[a for l in v.stdout.splitlines()[1:]if(a:=list(map(int,l.split())))and a[0]!=1]
 Y,n=catalog(d,True);assert len(rr)==n;ss='\n'.join([str(len(keep)),*['%s %s %s'%(*E[p],w.get(i,0))for i,p in enumerate(keep)],str(len(rr)),*[' '.join(map(str,a))for a in rr],str(len(Y)),*['%s %s'%a for a in Y]])+'\n'
 with tempfile.TemporaryDirectory(dir='/tmp/ico_punc9')as td:
  t=Path(td);p=D/(k+f'_{dep}_tree.dat');r=subprocess.run(['/tmp/ico_punc9/splitCap',rt,t/'coef',p,str(dep)],input=ss,text=True,check=True,capture_output=True);print(r.stdout.strip(),flush=True);a=np.fromfile(t/'coef',dtype=np.uint16).reshape(-1,len(keep));assert np.all(a.max(axis=0)==4096)
  out=D/(k+f'_{dep}_dual.json')
  if out.exists():x=json.loads(out.read_text())['w']
  else:
   _,ii=np.unique(a.T,axis=0,return_index=True);b=a[:,ii].astype(float)/4096;z=linprog(np.ones(len(a)),A_ub=-csc_matrix(b.T),b_ub=-np.ones(len(ii)),bounds=(0,None),method='highs',options={'threads':1});assert z.success;x=[(int(ii[i]),int(round(float(v)*10**6)))for i,v in enumerate(-z.ineqlin.marginals)if round(float(v)*10**6)>0]
  b=np.zeros(len(keep),dtype=np.int64)
  for i,u in x:b[i]=u
  q=F(4096*sum(u for _,u in x),int(max(a@b)));out.write_text(json.dumps(dict(w=x,q=str(q),nrays=n,faces=len(Y),leaves=len(a)),separators=(',',':'))+'\n')
  print('exact generalized shared component capacity',k,'split-depth',dep,q,float(q),'BOUND'if q>10 else'OPEN',flush=True)
if __name__=='__main__':run(int(sys.argv[1]),tuple(map(int,sys.argv[2:]))if len(sys.argv)>2 else target)
