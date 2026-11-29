"""True separation oracle for ANY weighted ordinary rectangle, via whole 1,509,714 physical census. Stop upon a strictly >6 integer certificate; don't call incomplete optimization a proof."""
from polar_four_tree_external import np,linprog,csr_matrix
from polar_ranktwo_five_relaxed import forced
from polar_dd_audit import dd
import subprocess,json,sys
from pathlib import Path
from itertools import chain
def solve(tag):
 p=Path('polar_ranktwo5_'+tag+'.json')
 if p.exists():E=list(map(tuple,json.loads(p.read_text())['E']))
 else:E=sorted(dict(forced())[tag])
 iw={e:k for k,e in enumerate(E)};mat=[iw.get((i,j),-1)for j in range(32)for i in range(30)];P=subprocess.Popen(['/tmp/ico_ranktwo_bare_price','../ico_mining/ico_rects.json'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True);D=(0,2,4,6,16 if tag=='k22a16' else 8);Y,_=dd(D,'/tmp/ico_polar_dd');seen=set();rr=[];cc=[]
 def put(r,c):
  if(r,c)in seen:return
  t=len(seen);seen.add((r,c));n=[]
  for k,(i,j)in enumerate(E):
   if r>>i&c>>j&1:n.append(k)
  rr.extend([t]*len(n));cc.extend(n)
 for r,c in Y:put(r,c)
 for it in range(120):
  A=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(len(seen),len(E)));z=linprog(-np.ones(len(E)),A_ub=A,b_ub=np.ones(len(seen)),bounds=(0,None),method='highs');assert z.success;w=np.rint(z.x*10**7).astype(np.int64).tolist();total=sum(w);P.stdin.write(' '.join(map(str,[10**7+100,220,*[w[t]if t>=0 else 0 for t in mat]]))+'\n');P.stdin.flush();t=list(map(int,P.stdout.readline().split()));mx,n=t[:2];assert len(t)==2+2*n;print(tag,it,'facets',len(seen),'strictly verified demand vs whole support',total,mx,'ratio',round(total/mx,6),'relax',round(-z.fun,6),'new',n,flush=True)
  if total>6*mx:
   Path('polar_ranktwo5_strict_'+tag+'.json').write_text(json.dumps({'tag':tag,'E':E,'w':w,'total':total,'cap':mx},separators=(',',':'))+'\n');break
  if -z.fun<5.9995 or n==0:break
  for r,c in zip(t[2::2],t[3::2]):put(r,c)
 P.stdin.close();P.wait()
if __name__=='__main__':solve(sys.argv[1])
