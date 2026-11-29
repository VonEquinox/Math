'''Stable inclusion/exclusion selection of full circuit-dictionary files within a circuit-count window; deterministic output for clean replays.'''
from pathlib import Path
from collections import defaultdict
import sys

def go(n,lo,hi,lim,output):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);i=h+1;K=int(t[h]);G=defaultdict(list)
 for _ in range(K):
  x=t[i].split();N=int(x[1]);j=i+1+int(x[N+2]);z=(t[i:j],x[0]);i=j
  if lo<=N<=hi:G[N].append(z)
 S=[]
 for N,Z in sorted(G.items()):
  # Interleaved branch choices: no-zero, uniform, mixed and zero types spread across source diagrams.
  if lim and len(Z)>lim:Z=[Z[h*(len(Z)-1)//max(1,lim-1)]for h in range(lim)]
  S.extend(Z)
 Path(output).write_text('\n'.join(t[:h]+[str(len(S))]+[x for z,v in S for x in z])+'\n');print(n,'chosen',len(S),'of',sum(map(len,G.values())),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:5]),sys.argv[5])
