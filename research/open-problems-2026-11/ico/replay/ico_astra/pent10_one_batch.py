from pent10_gamma_puncture import *
def run(k):
 p=O/'gamma_pentline';L=[tuple(map(int,l.split()))for l in(O/'independent_768.dat').open()];count=0
 for i,d in enumerate(L):
  f=p/('_'.join(map(str,d))+'.json')
  if f.exists()or i%2!=k:continue
  q=cert(d,f);count+=1;print('EXACT',i,str(float(q)),flush=True)
  if count>=7:return
 print('DONE_COMPLETE_SHARD',k,flush=True);sys.exit(21)
if __name__=='__main__':run(int(sys.argv[1]))
