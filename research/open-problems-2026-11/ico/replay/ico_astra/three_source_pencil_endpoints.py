"""Projective pencils for all enough-large row atoms at all exceptional 27/28 target sets, every real parameter and true endpoint, plus supporting Q(phi) coordinate generation (no non-native crosses may leave P)."""
from three_source_nearbalanced import *
from original_balanced_real import div,sub,mul,sumq
from fractions import Fraction as F
from three_source_one_triple_setup import en
from pathlib import Path
import subprocess,tempfile
def evaluate(D,exe):
 A,I,P=data();R=basis(A,P,D);S=prep(30)[0];assert len(R[0])==8
 # In each exceptional representative omitting three (or two) local equations,
 # their potential residual line has nonzero coordinate in equation D[0].
 assert any(sumq(mul(A[D[0]][i],R[i][k])for i in range(32))!=O for k in range(4,8))
 Y=[j for j in range(30)if j not in D];ds=[str(len(Y))]
 for j in Y:
  mark=I[j];frows=[i for i in range(32)if i not in mark]
  G=[]
  for k in range(4,8):
   pv,rr=ref([P[i]+[R[i][k]]for i in mark]);assert len(pv)==3 and 4 not in pv;v=[O]*4
   for i,a in enumerate(pv):v[a]=rr[i][4]
   r=[sub(R[i][k],sumq(mul(x,y)for x,y in zip(v,P[i])))for i in range(32)];assert all(r[i]==O for i in mark)
   G.append([div(r[i],S[i][j])for i in frows])
  ds.extend([str(j),str(sum(1<<i for i in mark)),*(en(g[i])for i in range(len(frows))for g in G)])
 K=json.loads((h/('three_source_biganchor_'+'_'.join(map(str,D))+'.json')).read_text());ds.append(str(len(K)))
 for B,J in K:
  ds.extend([str(len(B)),*(en((F(a),F(b)))for r in B for a,b in r)])
 p=subprocess.run([exe],input=' '.join(ds)+'\n',text=True,capture_output=True);assert p.returncode==0,(p.stderr,p.stdout);print('D',D,p.stdout.rstrip().splitlines()[-1],flush=True)
 return p.stdout
def main():
 if len(sys.argv)>1:ds=[tuple(map(int,sys.argv[1:]))]
 else:ds=[(0,1)]+[tuple(x[0])for x in json.loads((h/'three_source_omit3_catalog.json').read_text())if x[2]>7]
 with tempfile.TemporaryDirectory()as f:
  exe=Path(f)/'run';subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',str(h/'three_source_pencil_endpoints.cpp'),'-o',exe],check=True)
  for d in ds:evaluate(d,exe)
if __name__=='__main__':main()
