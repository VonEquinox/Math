"""The ten mandatory local targets in the eight-direction, 8+2 positive triangle scenario do not by themselves contradict sharing two small-circuit slots."""
from refined_cnf import O,sign
from reflection_search import vs
from construct_ico import U,add,mul,sub,neg
from residual_screen import div
from itertools import product,combinations
from fractions import Fraction as F
def q(a):return (F(a),F(0))
def vadd(*x):return tuple(sumq(col)for col in zip(*x))
def sumq(l):
 t=O
 for x in l:t=add(t,x)
 return t
def sc(a,V):return tuple(mul(a,v)for v in V)
def main():
 phi=(0,1);alpha=div(U,mul(q(4),phi));ga=div(sub(U,alpha),q(2));b=[(U,O,O),(U,O,O),(O,U,O),(O,U,O),(neg(div(alpha,ga)),q(-1),O),(neg(div(alpha,ga)),q(-1),O),(O,O,U),(q(-2),O,q(-1))]
 box=(U,phi,mul(phi,phi));g=[]
 for i,s in enumerate((alpha,ga,ga)):
  V=tuple(div(x,s)if j==i else O for j,x in enumerate(box));g.extend([sc(q(-1),V),V])
 g.extend([(O,O,O)]*2);targets=[]
 for s in product(range(2),repeat=3):
  k=[2*i+t for i,t in enumerate(s)];w=[alpha,ga,ga];assert vadd(*(sc(a,b[i])for a,i in zip(w,k)))==(O,O,O);y=vadd(*(sc(a,g[i])for a,i in zip(w,k)));assert y in vs;targets.append(vs.index(y))
 for i in range(2):
  ww=(q(F(1,2)),q(F(1,4)),q(F(1,4)));k=[i,6,7];assert vadd(*(sc(a,b[t])for a,t in zip(ww,k)))==(O,O,O);y=vadd(*(sc(a,g[t])for a,t in zip(ww,k)));assert y in vs;targets.append(vs.index(y))
 assert len(set(targets))==10;print('PASS true ten local P vertices in the shared-orientation cube+antipodal scenario, IDs',targets,'(not the whole 30-vertex polytope).')
if __name__=='__main__':main()
