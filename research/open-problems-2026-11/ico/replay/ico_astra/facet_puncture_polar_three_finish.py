"""Verify all 23 polar four-failure cone proposals after deleting one pentagon column. Twenty-two strict fractional certificates; for the residual do exact weighted integer multicover with all pairwise private restrictions and honest multiplicities, two independent recurrences. This would force at least FOUR original protected native pentavalent failures in any rank-ten punctured completion, independently of dimension or opposite shore assumptions."""
import sys,os
from pathlib import Path
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from facet_puncture_polar_gamma import allreps,cat,E,D,S,O,er,ec,sign,mul,sub
from functools import cache
import numpy as np,json,subprocess
from io import StringIO
@cache
def conflict(x,y):
 a,b=E[x];c,d=E[y];return a!=c and b!=d and S[a][d]!=O and S[c][b]!=O and sign(sub(mul(S[a][b],S[c][d]),mul(S[a][d],S[c][b])))>0
def real(i,dec=0):
 X=json.loads((D/f'row0polar_g3_{i}.json').read_text());d=tuple(map(int,X['key'].split('_')));assert d==allreps(3)[i][0]
 Y,n,W=cat(d,'/tmp/ico_polar_dd');assert n==X['nr']and len(Y)==X['ny'];V=np.asarray(Y,dtype=np.uint64);m=((V[:,0]>>er)&(V[:,1]>>ec)&1).astype(np.uint8);p=X['w2'];assert all(conflict(a,b)and t>0 for a,b,t in p);A=np.vstack([m,*[(m[a]|m[b])[None,:]for a,b,t in p]]);w=np.asarray([0]*len(E)+[t for _,_,t in p],dtype=np.int64);assert all(isinstance(x,int)and x>0 for a,x in X['w1'])
 for a,x in X['w1']:w[a]+=x
 cost=int(w[:len(E)].sum()+2*w[len(E):].sum());cap=int((w@A).max());assert [cost,cap]==X['cost']
 if cost>10*cap: return 'STRICT',cost,cap
 assert i==21 and cost>9*cap
 b=StringIO();print(len(E),len(w),len(Y),cap,0,file=b)
 for j,v in enumerate(w):print(1 if j<len(E)else 2,int(v),file=b)
 for j in range(len(E)):
  x=[k for k in range(len(E))if conflict(j,k)];print(len(x),*x,file=b)
 for a in A.T:
  v=np.where(a)[0].tolist();print(len(v),*v,file=b)
 tmp=Path('/tmp/ico_punc9');(tmp/'pol3quota.in').write_text(b.getvalue());results=[]
 for j,src in enumerate(('ten_refined_integer.cpp','ten_refined_second_integer.cpp')):
  s=(h/src).read_text().replace('10*den<goal&&goal<=11*den','9*den<goal&&goal<=10*den').replace('d>10*den&&d<=11*den','d>9*den&&d<=10*den').replace('dfs(a,11,goal)','dfs(a,10,goal)').replace('dfs(avail,11,goal)','dfs(avail,10,goal)').replace('dfs(A,11,goal)','dfs(A,10,goal)').replace('search(move(T),11)','search(move(T),10)');assert ',11,goal)'not in s
  fp=tmp/f'pol3q{j}.cpp';exe=tmp/f'pol3q{j}';fp.write_text(s);subprocess.run(['g++','-O3','-std=c++17',fp,'-o',exe],check=True);p=subprocess.run([exe,str(dec)],text=True,input=b.getvalue(),check=True,capture_output=True);results.append(p.stdout.strip())
 return results,cost,cap
if __name__=='__main__':
 seq=[21]if '--weak'in sys.argv else range(23)
 for i in seq: print('exact',i,*real(i),flush=True)
