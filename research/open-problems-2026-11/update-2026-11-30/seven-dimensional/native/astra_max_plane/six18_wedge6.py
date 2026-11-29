"""Complete high-coefficient excess filters in the wedge-positive, exactly six-genuine-cut 6D branch; a surviving excess vector is NOT a cover."""
from six18_wedge5 import *
import json
A0=(4,8,4);A1=(4,1,6);A2=(5,5,0)
rows=[((0,2,17),(D0,D0,D0)),((0,3,15),(D0,E0)),((0,6,9),(D0,D0,A0)),((1,2,7),(D0,E0,A0)),((0,7,7),(E0,A0)),((0,0,9),(E0,A1)),((0,8,5),(D0,A2))]
def main(lo,hi):
 for ix,(e,L)in enumerate(rows):
  if not lo<=ix<hi:continue
  fixed=sorted(L,key=lambda s:-len(arr(s,1)));st=Counter();n=11-len(L);states=set()
  for s in product(*(arr(x,i)for i,x in enumerate(fixed))):
   s4=7+sum(v[0]for v in s);s6=7+sum(v[1]for v in s);st['all']+=1
   if max(abs(s6))>sum(e):continue
   lb=np.maximum(0,(s4-sum(e)+23)//24);ub=(s4+sum(e))//24
   if any(ub<lb)or sum(lb)>n or sum(ub)<n:continue
   st['block']+=1
   if ok(*e,s4,s6):st['passing']+=1;states.add((tuple(s4),tuple(s6)))
  print(ix,e,dict(st),'distinct surviving spectra',len(states),flush=True)
if __name__=='__main__':import sys;main(int(sys.argv[1]),int(sys.argv[2]))
