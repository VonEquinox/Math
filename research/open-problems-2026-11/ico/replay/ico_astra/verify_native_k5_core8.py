"""The exact rank of the unaffected middle 10-row block of the prospective nine-term residual is eight. Checked both primal and dual; this is not nine/five-node infeasibility."""
from pathlib import Path
from fractions import Fraction
from functools import reduce
from itertools import combinations
import json,hashlib,gzip,tempfile,subprocess,shutil,sys
from refined_cnf import encode
from residual_screen import sign,mul,add,matrix_rank
h=Path(__file__).resolve().parent;t=h/'nativeGraph'
def main():
 Z=json.load((t/'forced233699955_1.json').open());Y=[[tuple(x)for x in r]for r in Z['S']];U=[{j for j,a in enumerate(row)if any(a)}for row in Y];m=[v for v in U if len(v)==10];assert len(m)==2 and not m[0]&m[1];D=[i for i,s in enumerate(U)if not any(v<=s for v in m)];assert len(D)==10;X=[Y[i]for i in D];C=json.load((t/'K5coreUpper.json').open());f=lambda s:tuple(Fraction(v)for v in s);A=[[f(s)for s in r]for r in C['U']];B=[[f(s)for s in r]for r in C['V']];assert len(A)==10 and len(B)==8 and all(len(r)==8 for r in A)and all(len(r)==30 for r in B)and all(sign(s)>=0 for r in A+B for s in r);assert all(tuple(x)==reduce(add,(mul(A[i][k],B[k][j])for k in range(8)),(0,0))for i,r in enumerate(X)for j,x in enumerate(r))
 M=json.load((t/'K5core7Meta.json').open());a=M['anchor'];assert all(X[i][j]!=(0,0)for i,j in a)and all(X[i][l]==(0,0)or X[k][j]==(0,0)for(i,j),(k,l)in combinations(a,2));print('PASS exact constructive width eight on all 300 fixed cells; normal rank',matrix_rank(X),'all factors nonnegative',flush=True)
 with tempfile.TemporaryDirectory(prefix='K5core8')as td:
  p=Path(td);cn=p/'f';pf=p/'proof';dt=p/'drat';encode(X,7,cn,a,True,True,False);assert hashlib.sha256(cn.read_bytes()).hexdigest()==M['sha256']
  with gzip.open(t/'K5core7.drat.gz','rb')as src,pf.open('wb')as dst:shutil.copyfileobj(src,dst)
  subprocess.run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',dt],check=True);f=subprocess.run([dt,cn,pf],capture_output=True,text=True,check=True);assert 's VERIFIED'in f.stdout;print(f.stdout[-150:]);print('PASS exact rank_+ = 8, hence among nine residual labels at most one avoids all ten fixed rows; these fixed rows alone cannot prove width nine impossible.',flush=True)
if __name__=='__main__':main()
