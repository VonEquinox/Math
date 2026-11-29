from seven19_walsh import *
from itertools import accumulate
def main(path):
 H=signatures();C=sorted(H,key=lambda s:sum(x*y for x,y in zip(s,weight)));N=0
 with open(path,'w')as f:
  for s in C:
   V=[v[1:]for v in H[s]];W=[f8(v)for v in V];assert len({u[0]for u in W})==1
   a4=[list(accumulate(sorted(ft(v),reverse=True)))for v in V];p4=[list(accumulate(sorted((u[0]+u[1]for u in zip(ft(v)[:35],ft(v)[35:])),reverse=True)))for v in V];fs=list(map(max,zip(*a4)));gp=list(map(max,zip(*p4)));print(*s,W[0][0],min(u[1]for u in W),max(u[2]for u in W),min(u[2]for u in W),max(u[1]for u in W),*fs,*gp,file=f)
 print('total',len(C),flush=True)
if __name__=='__main__':main(sys.argv[1])
