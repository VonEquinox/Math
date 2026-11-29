"""Independent 'retain all but <=1' explicit code selections. Solves the inverse map problem compared to source-surplus propagation."""
from itertools import combinations
from pathlib import Path
import sys
def go(n):
 src=Path(f'/tmp/ico_gald{n}.dat').read_text().splitlines();nq=int(src[2]);h=3+nq;num=int(src[h]);i=h+1;rest=[]
 for z in range(num):
  q=src[i].split();name,N=q[0],int(q[1]);C=list(map(int,q[2:2+N]));Nperm=int(q[2+N]);G=[list(map(int,t.split()))for t in src[i+1:i+1+Nperm]];i+=1+Nperm
  if N>n+1:continue
  if N==n:rest.append([name+'_none_1',C]);continue
  unseen={k for k in range(N)if C[k].bit_count()!=1}
  while unseen:
   p=min(unseen);orb={p};st=[p]
   while st:
    j=st.pop()
    for g in G:
     if g[j]not in orb:orb.add(g[j]);st.append(g[j])
   unseen-=orb;rest.append([name+f'_omit{p}_{len(orb)}',[v for k,v in enumerate(C)if k!=p]])
 with open(f'/tmp/ico_gelexplicit{n}.dat','w')as f:
  f.write('\n'.join(src[:h])+'\n');print(len(rest),file=f)
  for a,C in rest:print(a,*C,file=f)
 print('explicit J instances',n,len(rest),flush=True)
if __name__=='__main__':go(int(sys.argv[1]))
