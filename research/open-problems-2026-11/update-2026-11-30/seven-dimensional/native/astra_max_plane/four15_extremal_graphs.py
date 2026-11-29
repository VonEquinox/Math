"""Exact cut graphs of four-dimensional, 15-sheet 7-covers with maximal actual cut count 11; noncuts may originally have arbitrary nonmaximal traces. Adapt the verified 15-row graph DFS to the relevant smaller resource pair. No optimizer."""
from pathlib import Path
import sys,subprocess
from four_truecuts import D
P=Path(__file__).resolve().parent
def run(out,marked=0):
 d=Path(out);d.mkdir(parents=True,exist_ok=True);s=(P/'four16_highcut_catalog.cpp').read_text().replace('if(c<11||c>14)continue;','if(c!=11||*max_element(w.begin(),w.end())>2)continue;').replace('int n=16-c;','int n=15-c;').replace('for(int i=11;i<=14;i++)','for(int i=11;i<=11;i++)');f=d/'src.cpp';f.write_text(s);q=sorted({h>>1 for h in D if h.bit_count()<8},key=lambda v:(-v.bit_count(),v));mp=sum(1<<((1<<i)-1 if i<4 else 14)for i in range(5)if marked>>i&1);F=[]
 for v in q:
  if not any(v&w==v and (v^w)&mp==0 for w in F):F.append(v)
 (d/'trace').write_text(''.join(str(v)+'\n'for v in F));subprocess.run(['c++','-O1','-std=c++17',f,'-o',d/'run'],check=True);subprocess.run([d/'run',d/'trace',d/'catalog',str(marked)],check=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)
