'''Symmetrized additive lower bound on all refined determinant-pair covering constraints for Γ-constrained polar factors. Correlates common labels at pairs, with and without any target-degree quotas.'''
from positive_orbits import *
from fractions import Fraction as Q
from scipy.optimize import linprog
import numpy as np,json
def main():
 S=list(zip(*load(False)));E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O];ix={q:i for i,q in enumerate(E)};G0=[[ix[g[32+i],g[j]]for i,j in E]for g in G];X=json.loads((here/'full_vertex_cones32_4.json').read_text());R=list(map(tuple,X['positive']));I={z:j for j,z in enumerate(R)};rg=[]
 for g in G:
  def im(x,dim,mode):return sum(1<<(g[32+i]if mode else g[i])for i in range(dim)if x>>i&1)
  rg.append([I[(im(r,30,1),im(c,32,0))]for r,c in R])
 rr={tuple(sorted({h[j]for h in rg}))for j in range(len(R))};O0=sorted(sum(1<<i for i in J)for J in rr);N=np.array([x.bit_count()for x in O0]);HH=[sum(1<<k for k,(r,c)in enumerate(R)if r>>i&c>>j&1)for i,j in E];C=[sum(1<<k for k,(r,c)in enumerate(R)if c>>j&1)for j in range(32)];keys=[];A=[];bb=[]
 def push(t,H,b):keys.append(t);A.append([(H&o).bit_count()for o in O0]);bb.append(b)
 for t,e in enumerate(E):
  if all(t<=g[t]for g in G0):push(('cell',t),HH[t],1)
 seen=set()
 for h,(i,j)in enumerate(E):
  for k,(a,b)in enumerate(E[:h]):
   if h*840+k in seen or i==a or j==b or S[i][b]==O or S[a][j]==O:continue
   if sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))<=0:continue
   for g in G0:
    v,w=g[h],g[k];seen.add(max(v,w)*840+min(v,w))
   push(('pair',h,k),HH[h]|HH[k],2)
 for j in range(32):
  if min(g[j]for g in G)==j:push(('col',j),C[j],1)
 print('rows',len(keys),'rect orbit variables',len(O0),flush=True);A=np.array(A);bb=np.array(bb)
 for sz in (1,2,3,4):
  b=np.array([sz if t[0]=='col'else y for t,y in zip(keys,bb)]);r=linprog(-b,A_ub=A.T,b_ub=N,bounds=(0,None),method='highs');assert r.success
  z=[Q(float(x)).limit_denominator(1000000)for x in r.x];assert all(sum(x*a for x,a in zip(z,A[:,j]))<=N[j] for j in range(len(O0)));d=sum(x*a for x,a in zip(z,b));print('polar Γ constrained full refined LP, min column multiplicity',sz,'exact dual demand',d,flush=True)
  (here/f'polar_refined_orbit_dual{sz}.json').write_text(json.dumps({'terms':[(t,str(x))for t,x in zip(keys,z)if x],'cost':str(d)},separators=(',',':'))+'\n')
if __name__=='__main__':main()
