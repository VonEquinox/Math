"""Which five-dimensional sevenfold 17-sheet contractions are ALREADY FORCED TO HAVE >=7 actual cuts by the exact 46080 six-cut template theorem? Generate directly from 1024 native templates of the reference excess; all remaining orientations are obtained by S6 relabeling."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter,defaultdict
from functools import cache
import json,numpy as np,sys
P=Path(__file__).parent;E=list(combinations(range(8),2));F=list(combinations(range(6),2))
@cache
def load():
 f=P/'certificate_examples'/'five17_sixcut_templates.json.gz'
 import gzip
 with gzip.open(f,'rt')as fp:r=json.load(fp)
 masks={sum(1<<i for i,q in enumerate(row)if q)for ids,row in r};per=[[1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in permutations(range(6))];G=set()
 for g in masks:
  I=[j for j in range(15)if g>>j&1]
  for p in per:G.add(sum(p[j]for j in I))
 A=np.zeros(32768,dtype='uint8');A[list(G)]=1
 for i in range(15):
  ii=np.arange(32768);ix=ii[(ii>>i&1)==0];A[ix]|=A[ix|(1<<i)]
 return A,G
def blocks(ed,sub):
 d=[{i}for i in range(8)]
 for i,j in sub:
  a=next(s for s in d if i in s);b=next(s for s in d if j in s)
  if a is not b:d.remove(a);d.remove(b);d.append(a|b)
 return sorted(d,key=min)
def get(g,all0=False):
 A,_=load();ed=[e for j,e in enumerate(E)if g>>j&1];pair={}
 for sub in combinations(ed,2):
  blk=blocks(ed,sub);mp={i:j for j,s in enumerate(blk)for i in s};qs=[tuple(sorted((mp[i],mp[j])))for i,j in ed if (i,j)not in sub];assert all(i!=j for i,j in qs)and len(qs)==len(set(qs));fix=sum(1<<F.index(q)for q in qs);pair[sub]=(blk,fix,int(A[fix]))
 return pair
def input83(f):
 stop4={118886432,206578368,206966848,218408992};stop7={177344576,220334112,220336160,220336192};out=[]
 for ll in Path(f).read_text().splitlines():
  g,p,tr=map(int,ll.split());ed={e for j,e in enumerate(E)if g>>j&1}
  if not 5<=p<=8 or tr or g in stop4|stop7:continue
  def a(i,j):return tuple(sorted((i,j))) in ed
  if any(sum(a(i,s)and a(j,s)for s in range(8)if s not in(i,j))>=2 for i,j in E):continue
  out.append(g)
 return out
if __name__=='__main__':
 A,G=load();Z=input83(sys.argv[1]);print('6-cut5D true graphs',len(G),'subgraphs',int(A.sum()),'7D',Counter(g.bit_count()for g in Z));assert len(Z)==83;seen=Counter();l=[]
 for g in Z:
  h=get(g);n=sum(not y[-1]for y in h.values());seen[g.bit_count(),n]+=1;l.append((g,g.bit_count(),n))
 print('graph edge-pairs forced >=7',sorted(seen.items()));Path(sys.argv[2]).write_text('\n'.join(' '.join(map(str,x))for x in l)+'\n')
