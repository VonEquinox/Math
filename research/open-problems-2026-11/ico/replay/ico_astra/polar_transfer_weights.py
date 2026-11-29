"""Select a portfolio weight designed on other cones, transported as an exact candidate on a new target; later ray/dual replay, not this scout, is the proof."""
from polar_value_capacity import pre,G,S,here
from refined_cnf import O
from itertools import combinations
import json,sys,numpy as np
from fractions import Fraction
def group(d):return [g for g in G if {g[j]for j in d}==set(d)]
def orbs(d):
 g=group(d);E={(i,j)for i in range(30)for j in range(32)if S[i][j]!=O};out=[]
 while E:
  i,j=min(E);a={(t[32+i],t[j])for t in g};assert a<=E;E-=a;out.append(a)
 return out
def select(D):
 oo=orbs(D);allc=[];labels=[]
 for ds in ([],[0,2],[0,4],[0,6],[0,2,8],[0,2,16],[0,4,12]):
  g0=group(ds);name='_'.join(map(str,ds))or'full';f=here/f'polar_value_exact_{name}.json';X=json.loads(f.read_text());OO=orbs(ds);w0={(i,j):v/X['wscale']for v,orb in zip(X['w'],OO)for i,j in orb};ws={}
  imgs=[g for g in G if not ds or set(g[j]for j in ds)<=set(D)or len(ds)==3 and len(set(g[j]for j in ds)&set(D))==2]
  for g in imgs:
   W={(g[32+i],g[j]):v for (i,j),v in w0.items()};ca=np.asarray([sum(W[e]for e in o)/len(o)for o in oo]);ts=tuple(np.round(ca,10));ws[ts]=ca
  for c in ws.values():allc.append(c);labels.append(name)
 C=np.asarray(allc);size,T,rs,V=pre(D);mark=np.asarray(size)@C.T;worst=np.zeros(len(C));
 for r,c,J in T:
  z=np.zeros(len(C))
  for n,j,idx,rows,M,o in J:z+=n*np.max((M/M.max(axis=1)[:,None])@C[:,o].T,axis=0)
  worst=np.maximum(worst,z)
 ix=int(np.argmax(mark/worst));v=C[ix];rat=mark[ix]/worst[ix];print('portfolio sparse ray-sampled score',D,len(C),labels[ix],rat,flush=True)
 name='_'.join(map(str,D+[-2]));(here/f'polar_value_capacity_{name}.json').write_text(json.dumps({'weights':v.tolist(),'from':labels[ix],'sample_score':rat})+'\n')
if __name__=='__main__':select(list(map(int,sys.argv[1:])))
