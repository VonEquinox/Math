"""Replay every profile once. Many root proofs repeat a price; cache the all-labelled maxima by price and by layer signature, with 64-bit bound checks. Fallback independent exhaustive tree verifier. Do not trust counts from generator logs."""
from seven19_bulk_orbit_prices import get
from seven19_orbit_proof import test,pack
from pathlib import Path
from collections import Counter
import sys,json,gzip,numpy as np
def run(j,f,skip=()):
 J=get(j);M=json.load(gzip.open(f,'rt'));P=J['profiles'];assert sorted(map(int,M))==[k for k in range(len(P))if k not in skip];dims=np.array(J['target'],dtype=np.int64);p=len(J['layers']);rr=np.array(J['layers']);O=J['options'];cache={};n=0;easy=0
 for k,(e,prof)in enumerate(P):
  if k in skip:continue
  tr=M[str(k)]
  if tr[0]=='p':
   key=tuple(tuple(v)for v in tr[1]);D=np.r_[dims,-dims[:p]-np.array(e)[rr]]
   if key not in cache:
    w=np.zeros(len(D),dtype=np.int64);assert len({i for i,c in key})==len(key)and all(0<=i<len(w)and c>=0 for i,c in key)
    for i,c in key:w[i]=c
    assert sum(map(int,w))*max(10000,2*int(abs(D).max()))*20<2**61;v=w[:len(dims)].copy();v[:p]-=w[len(dims):];cache[key]=(w,v,{})
   w,v,dd=cache[key]
   for i,m in prof:
    if i not in dd:dd[i]=int((O[str(i)]@v).max())if len(O[str(i)])else None
   if all(dd[i]is not None for i,m in prof)and sum(m*dd[i]for i,m in prof)<int(D@w):n+=1;easy+=1;continue
  n+=test(J,k,tr)
 print('PASS',J['graph'],len(M),'profiles',n,'verified integer nodes',easy,'pooled leaves, independently applied',len(cache),'price families',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--subset':
  j,cert=sys.argv[2:4];M=json.load(gzip.open(cert,'rt'));n=len(get(j)['profiles']);run(j,cert,set(range(n))-set(map(int,M)));sys.exit()
 j,cert=sys.argv[1:3]
 if len(sys.argv)>3:pack(get(j),sys.argv[3],cert)
 run(j,cert)
