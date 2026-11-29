from unit_without_cut_explore import *
def run(N):
 B=list(parts(N-2));A=np.array([sig(N,b)for b in B]).T;h=np.array([N-b.count(1)for b in B]);best=None
 for lim in range(2,(N+1)//2+2):
  I=np.flatnonzero(h>=lim)
  if not len(I):break
  s=linprog(np.zeros(len(I)),A_eq=A[:,I],b_eq=np.ones(N//2),options=dict(threads=1)); 
  if not s.success:break
  best=(lim,[(B[i],float(v))for i,v in zip(I,s.x)if v>1e-8])
 print(N-1,'smax',best[0],best[1],flush=True)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):run(n)
