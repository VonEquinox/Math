from pent10_gamma_puncture import *
from pent10_pentline_physical import positions
def main(k,s):
 L=positions();p=O/'gamma_pentline'
 for i,d in reversed(list(enumerate(L))):
  f=p/('_'.join(map(str,d))+'.json')
  if i%s!=k or f.exists():continue
  q=cert(d,f);print('RECHECK',i,d,float(q),'BOUND'if q>10 else 'OPEN',flush=True)
 print('DONE individual geometry shard',k,flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
