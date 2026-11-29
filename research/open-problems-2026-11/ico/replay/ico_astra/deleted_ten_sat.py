'''An attempted full r+ ≥11 robust minor after a single signed row or column omission. SAT inputs use only monotone necessary refined rectangle and rank10-survival conditions. With --sparse, closes only the chosen true-code sparse (5D) branch.''' 
from deleted_ten_half import *
from itertools import combinations
import shutil

def go(side,k,mode,secs):
 full=load(False);rr=[i for i in range(32)if side or i!=k];cc=[i for i in range(30)if not side or i!=k];S=[[full[f][v]for v in cc]for f in rr];Q=run(side,k);A=best_fooling(S,1.25);sparse=mode=='sparse';basename=f'ico_delsolo_{side}_{k}_{mode}';raw=f'/tmp/{basename}.raw';cnf=f'/tmp/{basename}.cnf';V=encode(S,10,raw,A,close=not sparse);extr=[]
 for s,slots in [(0,rr),(1,cc)]:
  pref='b'if s else'a';
  for mask in Q[s]:
   for l in range(10):extr.append([V[pref,i,l]for i,k0 in enumerate(slots)if mask>>k0&1])
 if sparse:
  pref='b'if side else'a';other='a'if side else'b';M=len( cc if side else rr);M0=len(rr if side else cc)
  for i in range(M):
   for U in combinations(range(10),4):extr.append([-V[pref,i,l]for l in U])
  # Only enlarge the opposite shore to maximal row-blocker or column-blocker while preserving sparse chosen shore.
  for i in range(M0):
   for l in range(10):extr.append([V[other,i,l]]+[V[pref,j,l]for j in range(M)if (S[i][j]if side else S[j][i])==O]);
 with open(raw,'rb')as src,open(cnf,'wb')as dest:
  a,b,nv,nc=src.readline().split();dest.write(f'p cnf {int(nv)} {int(nc)+len(extr)}\n'.encode());shutil.copyfileobj(src,dest);dest.writelines((' '.join(map(str,c))+' 0\n').encode()for c in extr)
 Path(raw).unlink();sol=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';print('encoding',side,k,mode,'vars',nv,'clauses',nc,'universal clauses',len(extr),'file',cnf,flush=True)
 with (here/(basename+'.log')).open('w')as log:p=sb.run([str(sol),'-t',str(secs),cnf],stdout=log)
 print('solver outcome',side,k,mode,p.returncode,'No DRAT certification requested in this first scout.',flush=True)
if __name__=='__main__':go(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
