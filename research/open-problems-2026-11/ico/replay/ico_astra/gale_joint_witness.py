'''Reconstruct two universal forced-contribution obstructions from partial true positive-circuit assignments. Exact Q(sqrt(5)), no CSP or stored integer quotas needed.'''
from refined_cnf import load,O,sign,sub,mul
from residual_screen import div
from construct_ico import U,add
from itertools import combinations
from collections import defaultdict
from pathlib import Path
import re,sys,json

def explain(n,ass,verbose=True):
 S=load(False);S=list(zip(*S))if n==32 else S;fo=[sum(c for c in [])for f in S];priv=defaultdict(list)
 for f,r in enumerate(S):
  u=0
  for v,h in ass.items():
   if r[v]==O:u|=h
  for v,h in ass.items():
   if r[v]==O:continue
   left=h&~u
   if not left:return None
   if left.bit_count()==1:priv[left.bit_length()-1].append((f,v))
 b=defaultdict(dict);pairbad=[]
 def force(cell,k,ratio,a,other):
  rr=b[cell].get(k)
  if rr is None or sign(sub(ratio,rr[0]))>0:b[cell][k]=(ratio,a,other)
 for k,D in priv.items():
  for f,v in D:force((f,v),k,U,(f,v),(f,v))
  for(f,i),(g,j)in combinations(D,2):
   if f==g or i==j:continue
   num=mul(S[f][i],S[g][j]);den=mul(S[f][j],S[g][i]);
   if den==O or sign(sub(num,den))>0:pairbad.append((k,f,i,g,j));continue
   q=div(num,den);force((f,j),k,q,(f,i),(g,j));force((g,i),k,q,(f,i),(g,j))
 bad=[]
 for cell,kls in b.items():
  s=O
  for q,a,e in kls.values():s=add(s,q)
  if sign(sub(s,U))>0 and all(sign(sub(U,q))>0 for q,a,e in kls.values()):bad.append((cell,kls,s))
 if verbose:
  print('side',n,'actual assigned vertex count',len(ass),'private marks',sum(map(len,priv.values())),'binary incompatible pairs',len(pairbad),'strictly subunit joint contradictions',len(bad))
  for cell,ks,s in bad[:8]:print('cell',cell,'ratios',ks,'sum',s)
 return pairbad,bad

def source_file(file):
 z=open(file).readline();v=z.split(' assignment ')[1].strip().rstrip(',');return {int(a):int(b)for a,b in(x.split(':')for x in v.split(','))}

if __name__=='__main__':
 for n in(30,32):
  src=Path(__file__).parent/f'gale_quota{n}d3.example';A=source_file(src);print('assignments',A);r=explain(n,A);assert r[1]
