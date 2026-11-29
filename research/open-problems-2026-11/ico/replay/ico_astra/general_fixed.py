from equivariant_cnf import *
from reflection_search import G,Gtab,tables,action

def reps(name):
 g,p=groupelt(name);assert p==2;S=load(False);Rm=[sum(1<<j for j,x in enumerate(r) if x!=O) for r in S];H=[]
 for t in G:
  if all(g[t[i]+32*(i>=32)]==t[g[i]+32*(i>=32)] for i in range(62)):H.append((tables(t[:32],32),tables(t[32:],30)))
 opts={(1<<30)-1}
 for i in range(32):
  if i>g[i]:continue
  v=Rm[i]&Rm[g[i]];opts|={u&v for u in opts}
 out=set();total=0
 for c in opts:
  if not c:continue
  a=sum(1<<i for i,v in enumerate(Rm) if c&v==c)
  if a:out.add(min((action(q,a),action(l,c)) for q,l in H));total+=1
 print(name,'normalizer',len(H),'stable maximal rectangles',total,'reps',len(out),flush=True);return sorted(out)
if __name__=='__main__':
 for a in sys.argv[1:]:reps(a)
