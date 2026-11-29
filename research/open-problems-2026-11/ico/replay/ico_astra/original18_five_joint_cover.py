"""Explicitly signed high-contact surplus, separately per shore, on 25 true native grid points with at most 13 off-plane points. Direct rank certificates valid for arbitrary reals. Fields stored sparsely and quota statuses rechecked, not counted if incompletely generated."""
from original18_four_two_shore_cover import *
from original17_highface_finish import integer
from math import lcm
from itertools import chain
import inspect,time
def adapted(d,fn):
 m='_'.join(map(str,d));ind=h/'original18_five_unconditional';out=h/'original18_five_joint';out.mkdir(exist_ok=True);z=json.loads(fn.read_text());groups=[dict(mask=a,h=[list(chain.from_iterable(integer([tuple(map(Fr,x))for x in r])))for r in mat])for a,mat in z];dim=3+dict((tuple(a),k)for a,o,k in json.loads((h/'original18_five_defect_supports.json').read_text()))[d]
 src=inspect.getsource(run);a=src.index(" m='_'.join(");b=src.index(" p=241;",a);src=src[:a]+""" m='_'.join(map(str,D));d=outdir;L=sorted([(v['mask'],tuple(tuple(u)for u in v['h']))for v in groups],key=lambda z:(z[0].bit_count(),z),reverse=True);dim=amb
"""+src[b:];src=src.replace('for a in range(4,8):walk(all0,all0,26-3*a,26-3*(14-a),(),())','for a in range(4,7):walk(all0,all0,25-3*a,25-3*(13-a),(),())');ns={};exec(src,dict(run.__globals__,outdir=out,groups=groups,amb=dim),ns);ns['run'](d)
if __name__=='__main__':
 idx,step=map(int,sys.argv[1:3]);items=json.loads((h/'original18_five_defect_supports.json').read_text());ind=h/'original18_five_unconditional';out=h/'original18_five_joint';out.mkdir(exist_ok=True)
 for ds,o,k in items[idx::step]:
  d=tuple(ds);m='_'.join(map(str,d));f=ind/(m+'_masks.json');t0=time.time()
  while not f.exists():
   if time.time()-t0>600:raise ValueError(('no exact large masks',d))
   time.sleep(1)
  if not(out/(m+'_flats.json')).exists():adapted(d,f)
