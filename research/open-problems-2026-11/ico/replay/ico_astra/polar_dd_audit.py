from polar_partial_gamma import info
from refined_cnf import here
from polar_line_residual import equations,physical
import subprocess,json,sys
from itertools import combinations
S,A,B,I=info()
H=[]
for row in A:
 h=[]
 for a,b in row:
  assert a*b==0 and a in (-1,0,1)and b in(-1,0,1)
  h.append(int(a+2*b))
 H.append(h)
def dd(D,exe):
 h=equations(D,H,A,I);data=' '.join(map(str,[len(h),*(x for r in h for x in r)]))+'\n';s=subprocess.run([exe],input=data,text=True,check=True,capture_output=True);N,mx,p,*L=map(int,s.stdout.split());assert N==len(L)==len(set(L));M=[sum(1<<k for k,y in enumerate(L)if y>>i&1)for i in range(30)];allr=(1<<N)-1;f=[]
 for b in B:
  q=0
  for i in range(30):
   if b>>i&1:q|=M[i]
  f.append(allr^q)
 seen={allr};todo=[allr];Y=set()
 while todo:
  v=todo.pop()
  for a in f:
   s=v&a
   if not s or s in seen:continue
   seen.add(s);todo.append(s);r=sum(1<<i for i,x in enumerate(M)if x&s);c=sum(1<<j for j,b in enumerate(B)if not(b&r));Y.add((r,c))
 return sorted(Y),N
def test():
 for d in ([],[0,2],[0,4],[0,6]):
  y,r=dd(d,'/tmp/ico_polar_dd');p=here/('full_vertex_cones32_4.json'if not d else 'polar_partial_gamma_0_'+str(d[1])+'.json');assert y==sorted(map(tuple,json.loads(p.read_text())['positive']));print('PASS independent actual Q(phi) ray geometry',d,'rays',r,'proper target label rectangles',len(y),flush=True)
if __name__=='__main__':test()
