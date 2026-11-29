'''Six private slack entries on the actual icosidodecahedron: all owned-cell binary tests pass, but exact alternating path product prevents single-label ownership.'''
from refined_cnf import load,O,mul,sub,sign
from construct_ico import U
from itertools import combinations,permutations
from random import Random
from functools import reduce
from pathlib import Path
from math import prod
from array import array
import json
H=Path(__file__).parent
def go():
 S=load(False);n=30;m=32;r=Random(20261128);T=array('H');T.fromfile(open('/tmp/ico_quotas30.bin','rb'),(n*m)**2)
 f=H/'private_six_cycle.json'
 def samples():
  if f.exists():x=json.loads(f.read_text());yield x['rows'],x['cols'];return
  for k in range(500000):yield r.sample(range(m),3),r.sample(range(n),3)
 for a,b in samples():
  Y=[(a[i],b[i])for i in range(3)];Z=[(a[i],b[(i+1)%3])for i in range(3)];w=Y+Z
  if any(S[i][j]==O for i,j in w):continue
  if any(T[(i*n+j)*(n*m)+h*n+k]>8192 for(i,j),(h,k)in combinations(w,2)):continue
  pr=lambda z:reduce(mul,(S[i][j]for i,j in z),U);x,y=pr(Y),pr(Z)
  if x==y:continue
  for(i,j),(h,k)in combinations(w,2):assert sign(sub(mul(S[i][k],S[h][j]),mul(S[i][j],S[h][k])))>=0
  print('facet rows',a,'target columns',b,'six proposed private cells of one label',w,'all 15 binary comparisons nonviolating; two alternating golden-integer products',x,'and',y,'differ. conditional certificate, not a full support or width lower bound.');f.write_text(json.dumps({'rows':a,'cols':b,'private_cells':w,'alternating_products':[x,y]})+'\n');return
 raise AssertionError('no example within cap')
if __name__=='__main__':go()
