"""Independent ordinary width-eleven support search: separate strict pair and joint-gauge violations afterwards."""
from refined_cnf import *
from reflection_search import Gtab,action
from near_symmetric_support import E,D,strict,anchors,compat
S=load(False)
def ordinary(path,w=11):
 num=(32+30)*w;cs=[]
 def new():
  nonlocal num;num+=1;return num
 def a(i,k):return 1+i*w+k
 def b(j,k):return 1+(32+j)*w+k
 for l in range(w):
  for i,j in D:cs.append((-a(i,l),-b(j,l)))
  for i in range(32):cs.append((a(i,l),*(b(j,l) for h,j in D if i==h)))
  for j in range(30):cs.append((b(j,l),*(a(i,l) for i,h in D if j==h)))
 zs=[]
 for i,j in E:
  z=[new() for l in range(w)];zs.append(z);cs.append(tuple(z));
  for l,v in enumerate(z):cs.extend(((-v,a(i,l)),(-v,b(j,l))))
 anc=anchors(list(range(len(E))),w)
 for l,x in enumerate(anc):cs.append((a(E[x][0],l),));cs.append((b(E[x][1],l),))
 for l in range(len(anc),w-1):
  prev=()
  for i in range(32):
   A,B=a(i,l),a(i,l+1);cs.append((*prev,-A,B))
   if i<31:
    v=new();cs.extend(((*prev,-A,-B,v),(*prev,A,B,v)));prev=(-v,)
 with open(path,'w') as f:f.write(f'p cnf {num} {len(cs)}\n');f.writelines(' '.join(map(str,v))+' 0\n' for v in cs)
 return zs

def explore(seconds,seed):
 import subprocess as sp
 path='/tmp/ico_ord_'+str(seed)+'.cnf';Z=ordinary(path);tool=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';ret=sp.run([str(tool),'--modelalllits',f'--seed={seed}','-t',str(seconds),path],capture_output=True);print('exit',ret.returncode,flush=True)
 if ret.returncode!=10:return
 v={int(t)for s in ret.stdout.decode().splitlines()if s.startswith('v ')for t in s[2:].split()if int(t)>0};rect=[(sum(1<<i for i in range(32)if 1+i*11+l in v),sum(1<<j for j in range(30)if 1+(32+j)*11+l in v))for l in range(11)];M=[sum(1<<k for k,(a,b)in enumerate(rect)if a>>i&1 and b>>j&1)for i,j in E];assert all(M)
 assert all(not(a>>i&1 and b>>j&1)for a,b in rect for i,j in D)
 bad=[(x,y)for x,y in strict if (M[x]|M[y]).bit_count()<2];priv={e for x,e in enumerate(E)if M[x].bit_count()==1};print('genuine ordinary cover, private',len(priv),'strict bad',len(bad),'sample',[(E[x],E[y])for x,y in bad[:3]],flush=True);(here/f'ordinary_cover_{seed}.json').write_text(json.dumps({'rectangles':rect,'violated_pairs':len(bad),'private':len(priv)})+'\n')
if __name__=='__main__':explore(int(sys.argv[1]),int(sys.argv[2]))
