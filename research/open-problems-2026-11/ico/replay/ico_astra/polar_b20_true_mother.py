"""After every physical endpoint mask of cost <=19 has been strictly excluded by ambient NMF submatrices (not just width19), every actual width20 model uses all20 available vertices. Consequently all its rays lie between the physical canonical endpoints; all mother inequalities are valid on the target section and jointly lift via Farkas. Only required PHYSICAL native columns and retained canonical endpoints are used; no optional vertex is forced."""
from polar_b19_intrinsic_mother import intrinsic,mother,h,sign,O
from polar_b20_twolevel_batch import old,budget
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from itertools import combinations
import sys,subprocess,json
def work(k,r,t):
 import polar_b17_last_joint as hp
 B=intrinsic(k,r);assert all(sign(x)>=0 for row in B for x in row)
 # Independently check clique first; if there is one of size12 no label assignment possible by itself.
 P=[(i,j)for i,q in enumerate(B)for j,x in enumerate(q)if x!=O];J=[[z for z,(a,b)in enumerate(P[:t])if B[i][b]==O or B[a][j]==O]for t,(i,j)in enumerate(P)]
 inp=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(J));ss=subprocess.run(['/tmp/ico_gfool2','12','16000000'],check=True,text=True,capture_output=True,input=inp).stdout.split();W=[P[int(i)]for i in ss[3:]];assert all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(W,2))
 print('mother source facet x target physical',k,r,len(B),len(B[0]),'zero cross fooling',len(W),flush=True)
 if len(W)>11:
  f=h/f'polar_b20_mother_fool_{k}_{r}.json';f.write_text(json.dumps(dict(k=k,r=r,W=W))+'\n');print('PASS true physical mother fooling-set exclusion',W,flush=True);return
 hp.get=lambda tag:B
 hp.run(1,t,'--replay'in sys.argv,k,r,f'polar_b20_mother_{k}_{r}')
def run():
 # Ascending source type not needed across independent subprocesses. Round-robin both cuts.
 X=[(2,416),(3,16387),(2,560),(3,16389),(2,2720),(3,16390),(2,49312),(3,16640),(2,49696),(2,49792)]
 def one(a):
  k,r=a
  with (h/f'polar_b20_mother_{k}_{r}.log').open('w') as f:subprocess.run([sys.executable,__file__,str(k),str(r),'360'],stdout=f,stderr=f,check=True)
  ok=(h/f'polar_b20_mother_{k}_{r}.json').exists()or(h/f'polar_b20_mother_fool_{k}_{r}.json').exists();print('mother 20 residual two-level branch',a,'PASS'if ok else'open',flush=True)
 with ThreadPoolExecutor(max_workers=2)as p:list(p.map(one,X))
if __name__=='__main__':
 if len(sys.argv)>=3:work(*map(int,sys.argv[1:4]))
 else:run()
