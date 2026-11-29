"""No LP, no cached native slack ratios, no C++ numeric cap matrix. Regenerate exact extreme-ray coordinates from a different DD implementation using rank adjacency. Direct golden-field comparison independently bounds each charged cell's actual contribution. Confirm the fractional support-only PRIMAL via every one of the actual 815 cells."""
from pent10_gamma_puncture import *
from construct_ico import mul,sub,sign,fl
from gamma_fast_verify import SS
d=(1,2,3,4,6,16,17,23,29);e='_'.join(map(str,d));Ndir=O/'numeric'
def run():
 H=[r for j,r in enumerate(A)if j not in (*D0,*d)];inp=' '.join(map(str,[len(H),*(v for r in H for v in r)]))+'\n';v=subprocess.run(['/tmp/ico_gamma_values','vectors'],input=inp,text=True,capture_output=True,check=True);lines=v.stdout.splitlines();z=list(map(int,lines[0].split()));L=[(xs[0],xs[1:])for l in lines[1:]if(xs:=list(map(int,l.split())))and xs[0]!=1];assert sorted(set(z[3:])-{1})==sorted(r for r,a in L);assert all(len(a)==32 and not(r&1)and all(sum(x*y for x,y in zip(a,b))==0 for b in H)for r,a in L)
 # Alternative rectangle closure uses sets of physical coordinate-zero names of each height ray.
 Y,n=catalog(d,True);assert n==len(L)
 v=json.loads((Ndir/('binary_'+e+'.json')).read_text());s=list(zip(*v['w']));w=dict(v['w']);assert all(x>0 for x in w.values());den=v['den']
 for p in keep:
  i,j=E[p];assert sum(q for k,q in w.items()if(Y[k][0]>>i&1)and(Y[k][1]>>j&1))>=den
 qc=F(sum(w.values()),den);assert qc==F(v['score'])<10
 X=json.loads((Ndir/(e+'.json')).read_text());U=[(*E[keep[i]],w)for i,w in X['w']];from functools import lru_cache
 @lru_cache(None)
 def ceilcap(i,l,j,x,y):
  a,b=SS[l][j],SS[i][j];v=lambda q:sign(sub(mul(b,(q*y,0)),mul(a,(4096*x,0))));q=int((4096*x/y)*(fl(a)/fl(b)))
  while v(q)<0:q+=1
  while v(q-1)>=0:q-=1
  return q
 maxV=0
 for r,c in Y:
  C=[a for s,a in L if not(s&~r)];I=[i for i in range(32)if r>>i&1];assert C and all(any(a[i]for a in C)for i in I)
  bounds={}
  for i in I:
   pos=[a for a in C if a[i]];b=[]
   for l in I:
    if l==i or not all(a[l]for a in pos):continue
    # Select a true maximum rational ratio, by cross multiplication; sharp for all heights on this face.
    x,y=0,1
    for a in pos:
     if a[i]*y>a[l]*x:x,y=a[i],a[l]
    b.append((l,x,y))
   bounds[i]=b
  val=sum(w*min([4096]+[ceilcap(i,l,j,x,y)for l,x,y in bounds[i]])for i,j,w in U if r>>i&1 and c>>j&1);maxV=max(val,maxV)
 q=F(4096*sum(w for i,j,w in U),maxV);lower=F(X['q']);assert maxV<=X['cap']and q>=lower>10
 print('PASS exact same',len(Y),'allowed gamma rectangles from',len(L),'reverse-rank physical height rays; binary fractional primal',qc,'<10 on all',len(keep),'required cells; exact golden coefficient capacity dual >=',q,'>= stored',lower,'>10. This separates two lower-bound methods, not an integer 10-cover witness.',flush=True)
if __name__=='__main__':run()
