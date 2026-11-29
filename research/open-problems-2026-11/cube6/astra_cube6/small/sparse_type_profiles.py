from itertools import combinations
from collections import defaultdict,Counter
from pathlib import Path
import sys,numpy as np
P=Path(__file__).resolve().parent;A=np.fromfile(P/'nonedge.bin','<u8');V=[s for s in range(1,128)if s.bit_count()<=3];Y=np.array([sum(1<<k for k,v in enumerate(V)if v.bit_count()==i)for i in [1,2,3]],np.uint64);J=np.bitwise_count(A[:,None]&Y).astype(int);L,C=np.unique(J,return_counts=True,axis=0);cols=[(24-s-p-t,60-10*s-2*p-t,int(s),int(p),int(t),int(n))for(s,p,t),n in zip(L,C)if s+p+t<24];cols=sorted(cols);e=int(sys.argv[1]);D=8*e-9;N=18-e;hist=Counter();num=Counter();shapes=set();mult=Counter()
def dfs(k,g,l,w,S,P,T):
 h=N-len(g)
 for z in range(min((51-w)//30,h)+1):
  a=2*e+3*(h-z)+S-49;b=10*e+9*(h-z)+6*z+P-147;t=20*e+12*(h-z)+18*z+T-245
  if min(a,b,t)<0:continue
  hist[len(g),z]+=1;num[(len(g),tuple(cols[i][0] for i in g))]+=1;shapes.add(tuple(cols[i][0] for i in g));mult[len(g)]+=int(np.prod([float(cols[i][-1]) for i in g]))
 for i in range(k,len(cols)):
  d,v,s,p,t,n=cols[i]
  if d+l>D:break
  if w+v<=51:dfs(i,g+[i],l+d,w+v,S+s,P+p,T+t)
dfs(0,[],0,0,0,0,0)
print(e,hist);print('rough labeled exposure',mult);print('allowed max expensive leaf risk',sorted(shapes,key=lambda t:(-len(t),t))[:40]);print('shape dist',Counter(map(len,shapes)))
