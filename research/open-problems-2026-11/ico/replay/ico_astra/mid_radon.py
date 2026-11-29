"""For any affine dependence on normalized midpoint rows, the positive and negative parts must touch the same label-coordinate supports.
Even without any prescribed label owning a contested cell, nonnegative sums separate the two. C++ searches candidate independent row sets."""
from mid_group_chains import *
from collections import Counter
import subprocess as sp
def rank_r(r,C):
 R=[row(b)for b in r];M=[sum(1<<l for l,(a,b)in enumerate(zip(R,r))if a>>i&1 and b>>j&1)for i,j in E];out=[]
 for side,P in enumerate([road,vc]):
  vv=r if side else R;A=[sum(1<<l for l,a in enumerate(vv)if a>>i&1 or a>>h&1)for i,h in P];D={v:i for i,p in enumerate(P)for v in p};rq=[set()for p in P]
  for e,m in zip(E,M):assert m;rq[D[e[side]]].add(m)
  g=[sorted(h,key=int.bit_count)for h in rq];g=[[a for a in s if not any(a!=b and a&b==b for b in s)]for s in g]
  C.stdin.write(str(len(P))+'\n');
  for a,s in zip(A,g):C.stdin.write(' '.join(map(str,[a,len(s),*s]))+'\n')
  C.stdin.flush();ar=list(map(int,C.stdout.readline().split()));out.append(ar)
 return out

def run_r(files):
 exe='/tmp/ico_radon';sp.run(['g++','-std=c++17','-O3','-march=native',str(here/'mid_radon.cpp'),'-o',exe],check=True);ch=sp.Popen([exe],stdin=sp.PIPE,stdout=sp.PIPE,text=True,bufsize=1)
 for f in files:
  sols=get_components(f,850);hist=Counter();ex={}
  for r in sols:
   ab=rank_r(r,ch);s=tuple(a for a,m in ab);hist[s]+=1
   if s not in ex:ex[s]={'columns':r,'witnesses':[m for a,m in ab]}
  print(f.name,'states',len(sols),'affine-Radon lower rank pairs',sorted(hist.items()),'eliminated',sum(v for(a,b),v in hist.items()if a+b>9),flush=True);(here/(f.stem+'_radon.json')).write_text(json.dumps([{'lower':s,'count':hist[s],**v}for s,v in ex.items()])+'\n')
 ch.stdin.close();ch.wait()
if __name__=='__main__':run_r(list(map(Path,sys.argv[1:])))
