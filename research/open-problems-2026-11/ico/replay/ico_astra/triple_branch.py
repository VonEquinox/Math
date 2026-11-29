"""Add a certified-orbit disjunction specifying three particular minimum-slack cells private to label zero.
This makes a conditional global (not symmetry-preserving) search branch, not an unrestricted proof by itself.
"""
from condition_private import *

def fromfile(Which,base,out):
 S=load(False);n,m,k=32,30,11;c=(n+m)*k;P={};
 for i,r in enumerate(S):
  for j,v in enumerate(r):
   if v==O:continue
   c+=k
   for l in range(k):c+=1;P[i,j,l]=c
 cc=json.loads((here/'private_triple_orbits.json').read_text())['cases'];cc=( [z for z in cc if len(z['full_inferred'])==4] if Which=='forced4' else [z for z in cc if z['type']==Which] );assert cc
 f=open(base,'rb');first=f.readline().split();v,c=map(int,first[2:]);old=v;extra=[];sels=[]
 for z in cc:
  v+=1;sels.append(v)
  for i,j in z['points']:extra.append([-v,P[i,j,0]])
 extra.append(sels)
 with open(out,'wb') as w:
  w.write(f'p cnf {v} {c+len(extra)}\n'.encode());shutil.copyfileobj(f,w)
  for q in extra:w.write((' '.join(map(str,q))+' 0\n').encode())
 print(Which,'cases',len(cc),'concrete pattern includes (1,6) by transitivity',flush=True)
if __name__=='__main__':fromfile(*sys.argv[1:])
