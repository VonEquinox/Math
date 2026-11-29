from pent10_gamma_puncture import *
from pent10_pentline_physical import positions
p=O/'gamma_pentline'
for i,d in enumerate(positions()):
 f=p/('_'.join(map(str,d))+'.json')
 if f.exists():continue
 q=cert(d,f);print('CHECK',i,float(q),'BOUND' if q>10 else 'OPEN',flush=True)
