"""If adding q arbitrary rows gives full rank at one prime, the true characteristic-zero
solution space has dimension at most q. Known rational pencil powers give a lower bound."""
import time,sys,numpy as np
from five_centered_even_blocks import make
from four_catalan_third import compact_full
def run(r,p,ns,per,q):
 k,D=20*r,39*r;t=time.monotonic();total=sum(count*max(0,k-1-((D-j)//2 if D%2==0 else (D-5+j)//2)) for j,count in ((2,10),(4,5)));a=make(k,D,p,ns,min(total,per))
 m,n=a.shape
 z=np.random.default_rng(371247).integers(0,p,(q,n),dtype=np.uint8)
 aa=np.empty((m+q,n),dtype=np.uint8);aa[:q]=z;aa[q:]=a;del a
 ok,j=compact_full(aa,p);print('pencil exponent',r,'q upper certificate',q,'succeeds',ok,'pivots',j,'columns',n,'seconds',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
