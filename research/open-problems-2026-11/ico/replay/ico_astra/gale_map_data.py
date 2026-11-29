from gale_types import *
from refined_cnf import load
from reflection_search import G
def gen(n,maxomit=1):
 S=load(False);S=list(zip(*S))if n==32 else S;faces={tuple(j for j,v in enumerate(a)if v==(0,0))for a in S};edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(faces,2)if len(set(f)&set(g))==2};assert len(edges)==60;F=sorted(faces|edges);qu=Path('/tmp/ico_grid'+('polar'if n==32 else'')+'.dat').read_text();W=[]
 if n==32:assert len({g[0]for g in G})==12 and len({g[1]for g in G})==20
 for s,c in sorted(ordertypes().items(),key=lambda x:len(x[1])):
  d=len(c)-n
  if not 0<=d<=maxomit:continue
  # Use exact automorphisms induced by permuting slots with identical pos-circuit incidence up to transpositions. Orbit-reduce omissions, not target orientations.
  c=[sum(1<<v for v in t)for t in c];cs=set(c);idx={v:q for q,v in enumerate(c)};gens=[]
  for a,b in combinations(range(11),2):
   new=[v^((1<<a)|(1<<b)) if (v>>a^v>>b)&1 else v for v in c]
   if set(new)==cs:gens.append([idx[x]for x in new])
  remaining=set(combinations(range(len(c)),d))
  while remaining:
   exc=min(remaining);st=[exc];orb={exc}
   while st:
    u=st.pop()
    for g in gens:
     h=tuple(sorted(g[v]for v in u))
     if h not in orb:st.append(h);orb.add(h)
   remaining-=orb;arr=[v for i,v in enumerate(c)if i not in exc];name=s+'_'+'_'.join(map(str,exc))+'_'+str(len(orb));W.append((name,arr))
 with open(f'/tmp/ico_galemap{n}.dat','w')as o:
  print(n,len(F),file=o);print(*(sum(1<<j for j in f)for f in F),file=o);o.write(qu);print(len(W),file=o)
  for a,b in W:print(a,*b,file=o)
 print('target',n,'reduced diagrams/omissions',len(W),list((a for a,b in W))[:15],flush=True)
if __name__=='__main__':gen(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 1)
