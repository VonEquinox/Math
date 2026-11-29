"""Strictly separate a transfer beyond *all* binary (support-only) nonnegative-weight duals: construct a rational primal fractional rectangle cover with mass <=10, then certify true quantitative per-label capacities with total >10. The first fact does not assert the existence of an integer ten-rectangle cover."""
from pent10_numeric_capacity import *
from math import ceil
def proof(d):
 import numpy as np
 from scipy.optimize import linprog
 from scipy.sparse import csc_matrix
 p=Ndir/('binary_'+('_'.join(map(str,d)))+'.json');Y,n=catalog(d);rows=np.asarray(Y,dtype=np.uint64);B=((rows[:,0]>>g.er[keep])&(rows[:,1]>>g.ec[keep])&1).astype(np.uint8);_,idx=np.unique(np.packbits(B,axis=1),axis=0,return_index=True)
 if p.exists():v=json.loads(p.read_text());w=v['w'];den=v['den']
 else:
  a=linprog(np.ones(len(Y)),A_ub=-csc_matrix(B[idx].astype(float)),b_ub=-np.ones(len(idx)),bounds=(0,None),method='highs',options={'threads':1});assert a.success
  t=10**7;w=[(i,ceil(x*t)+1)for i,x in enumerate(a.x)if x>1e-10];den=int(min(B[:,[i for i,x in w]]@np.array([x for i,x in w],dtype=np.int64)))
 ns=[i for i,x in w];ww=np.array([x for i,x in w],dtype=np.int64);assert len(set(ns))==len(ns)and min(ww)>0 and int(min(B[:,ns]@ww))==den;q=F(sum(int(x)for x in ww),den);v={'w':w,'den':den,'score':str(q),'maxrects':len(Y)};p.write_text(json.dumps(v,separators=(',',':'))+'\n');print('BINARY_FEASIBLE',d,'integer weights on',len(w),'admissible rectangles','fractional cost',str(q),float(q),flush=True)
 return q
def main():
 D=[]
 for di in(O/'gamma_pentsup',O/'gamma_cover'):
  for p in di.glob('*.json'):
   q=F(json.loads(p.read_text())['q']);d=tuple(map(int,p.stem.split('_')))
   if q<10:D.append((-q,d))
 seen=set()
 for _,d in sorted(D):
  if d in seen:continue
  seen.add(d);q=go(d,True)
  if q<=10:continue
  p=proof(d)
  if p<=10:print('PASS same puncture, same failure superset, same admissible geometric rectangles: NO binary weighted fractional certificate can reach >10, but rigorous true per-cell rate capacity certificate does!',d,p,q,flush=True);return
 print('no separator found, not a proof of equivalence',flush=True)
if __name__=='__main__':main()
