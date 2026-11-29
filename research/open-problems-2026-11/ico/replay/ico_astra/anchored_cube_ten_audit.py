"""Cyclic filtering plus exact golden/private NMF exclusion of the actual ten failure set, rather than excluding the valid local ten-vertex geometry."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction as Q
from positive_orbits import G,vs,here
from construct_ico import neg
from gamma_dd_census import catalog,weights,audit
from gamma_dd_weak import go as integer
from gale_partial_deformation import info
from left_fiber import ref
import sys,json
def run():
 H=Path(__file__).parent;D={tuple(map(int,l.split()))for l in(H/'cube_diameter_d10.dat').read_text().splitlines()};raw=len(D);S,B,A,K=info();P=[]
 while D:
  a=min(D);o={tuple(sorted(g[32+j]for j in a))for g in G};assert o<=D;D-=o;b=len(ref([K[j]for j in a])[0]);co=[i for i in a if len(ref([K[j]for j in a if j!=i])[0])<b]
  print('ten-set orbit',a,'physical',len(o),'rank',b,'coloops',co,flush=True)
  if not co:P.append((a,len(o)))
 print('original total',raw,'left cyclic orbits',len(P),'physical',sum(k for d,k in P),flush=True)
 (H/'gamma10_dd_certificates').mkdir(exist_ok=True);data=[]
 for d,o in P:
  key='_'.join(map(str,d));Y,N,_=catalog(d,'/tmp/ico_gam_dd_rank');w=weights(d,Y);q=audit(Y,w);(H/'gamma10_dd_certificates'/(key+'.json')).write_text(json.dumps({'q':str(q),'rays':N,'rects':len(Y),'w':[(i,str(t))for i,t in w]},separators=(',',':'))+'\n');result='FRACTIONAL'if q>11 else integer(10,list(d),0,True)if q>10 else 'OPEN';data.append(result);print(d,'rays',N,'faces',len(Y),'demand',q,'result',result,flush=True)
 print('FINAL anchored-cube-plus-diameter target results',Counter(data),flush=True)
if __name__=='__main__':
 if 'opposites'in sys.argv:(Path('/tmp/ico_opp30.dat')).write_text(' '.join(str(vs.index(tuple(neg(x)for x in v)))for v in vs)+'\n')
 else:run()
