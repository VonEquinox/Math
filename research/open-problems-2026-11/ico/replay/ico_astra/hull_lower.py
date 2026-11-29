"""RRCB necessity for the genuine 28-vertex truncation, encoded with all 32 old rows and two new facet rows."""
from lower28 import *
from construct_ico import U,dot,sub
from reflection_search import vs

def run():
 orig=load(False);J=list(range(2,30));S=[[s[j]for j in J] for s in orig];ns=[((2,-1),O,O),((-2,1),O,O)];S+= [[sub(U,dot(n,vs[j]))for j in J]for n in ns];n=len(S);m=28;k=10;assert n==34;name='/tmp/ico_hull10base.cnf';out='/tmp/ico_hull10.cnf';anchor=best_fooling(S,3);N=encode(S,k,name,anchor);B,C=393967375,72931325;cuts=set()
 for z in (here/'half_delete').glob('*.json'):
  src=json.loads(z.read_text());
  if not src.get('verified'):continue
  typ=src['type'];i=src['deleted'];b,c=(B^(1<<i),C)if typ=='r'else(B,C^(1<<i))
  for ar,ac in Gtab:
   b1,c1=action(ar,b),action(ac,c)
   if c1&3==0:cuts.add((b1,c1))
 cs=[];P=[(i,j)for i in range(n)for j in range(m)if S[i][j]!=O];nv=len(N);few={};
 for i,j in P:
  # Define a shortcut that the position has at MOST two covering rectangles; sufficient one-way implication.
  nv+=1;y=nv;few[i,j]=y;zz=[N['z',i,j,l]for l in range(k)];
  # sequential counter selector heavily covered else; cap using witnesses of >2 -> not few
  # Full direct triples per position; only 120 4-literal clauses per positive.
  for a,b,c in combinations(zz,3):cs.append([-y,-a,-b,-c]);
 for b,c in sorted(cuts):
  for l in range(k):
   cs.append([N['a',i,l]for i in range(32)if b>>i&1]);cs.append([N['b',j,l]for j,v in enumerate(J)if c>>v&1]);eligible=[]
   for i,j in P:
    if b>>i&1 and c>>J[j]&1:
     key=('thin',i,j,l)
     if key not in N:nv+=1;N[key]=nv;cs.append([-nv,N['z',i,j,l]]);cs.append([-nv,few[i,j]])
     eligible.append(N[key])
   cs.append(eligible)
 with open(name,'rb')as r,open(out,'wb')as w:
  h=r.readline().split();w.write(f'p cnf {nv} {int(h[3])+len(cs)}\n'.encode());shutil.copyfileobj(r,w)
  for q in cs:w.write((' '.join(map(str,q))+' 0\n').encode())
 print('hull+24 rank10 minors, every label must have a ≤2-covered cell in each core',nv,len(cs),flush=True)
if __name__=='__main__':run()
