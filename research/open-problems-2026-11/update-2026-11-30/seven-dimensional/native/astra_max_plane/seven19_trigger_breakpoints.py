"""Second exact physical source realization: for each first edge and each of its 21 possible target cuts solve the one-parameter affine system over R, collect all subset-sum breakpoints algebraically, and compare the entire resulting 127-point list with input. No table of special values of the split coefficient is assumed."""
from itertools import combinations
from pathlib import Path
import sys
def test(g,folder=None):
 E=list(combinations(range(8),2));G=[q for i,q in enumerate(E)if g>>i&1];cut=lambda i,j:sum(1<<s for s in range(1,128)if (s>>i^s>>j)&1);univ=(1<<128)-2;ctr={cut(*e)for e in E};charts=[];forbid=set();Q=set()
 for e in G:
  a,b=e;sl=univ^cut(a,b);rep=[i for i in range(8)if i not in e]+[a];red={i:j for j,i in enumerate(rep)};red[b]=6;old={tuple(sorted((red[i],red[j])))for i,j in G if (i,j)!=e};rs={}
  for u,v in combinations(range(7),2):
   cs=cut(rep[u],rep[v])&sl;rs[(u,v)]=cs
   if (u,v)in old or any(tuple(sorted((u,h)))in old and tuple(sorted((v,h)))in old for h in range(7)if h not in(u,v)):forbid.add(sl^cs)
   outside=[int(i in(u,v)) for i in range(6)];c=int(6 in(u,v));constant=0;breaks={}
   for s in range(1,128):
    i=s>>a&1;j=s>>b&1;base=sum((s>>z&1)*x for z,x in zip(rep,outside))+j*c;coef=i-j
    if not coef:
     if base==1:constant|=1<<s
    else:
     t=(1-base)*coef;breaks[t]=breaks.get(t,0)|1<<s
   Q.add(constant)
   for h in breaks.values():Q.add(h|constant)
  charts.append((sl,rs))
 for (x,_),(y,_)in combinations(charts,2):forbid.add(x&y)
 src=sorted(h for h in Q if h not in ctr and all(h&f for f in forbid));single=double=0
 for h in src:
  ctrig=sum((h&sl)in rs.values()for sl,rs in charts);assert ctrig in (1,2)
  single+=ctrig==1;double+=ctrig==2
 if folder:
  fn=Path(folder);f=fn.read_text().splitlines();n=int(f[0].split()[2]);old=[]
  for row in f[2:2+n]:
   a,b,*_=map(int,row.split());old.append(a+(b<<64))
  assert old==src
 print('independent all real split breakpoints',g,len(src),single,double,flush=True)
if __name__=='__main__':test(int(sys.argv[1]),sys.argv[2]if len(sys.argv)>2 else None)
