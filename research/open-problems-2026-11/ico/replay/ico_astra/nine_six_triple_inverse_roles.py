"""True double-axis K2x3 with reversed slot allocation: (A) three genuine one-slot sources vs two disjoint folded pairs; (B) two same-signed labels with one genuine opposing singleton plus two disjoint folded pairs. Four true off-axis failures and four exterior free labels in each. Numerical five-source golden boxes already reduce to 324. This file handles precisely the actual pre-contraction roles."""
from ten_seven_role_quota import *
from verify_ten_seven_all_roles import alt
import sys,os
def roles(D,P,mode,j,rev):
 Y=(alt if rev else cat)(tuple(sorted([*D,*(k for p in P for k in p)])));R=(alt if rev else cat)(D);dd=sum(1<<a for a in D);H=[sum(1<<p[s]for p in P)for s in range(2)];Z=[sum(1<<x for x in p)for p in P];M=H[0]|H[1]
 if mode=='three':raw=[(Y,H[0],H[1],2),(Y,H[1],H[0],2),*[(R,z,M^z|dd,1)for z in Z],(Y,0,M,4)]
 else:raw=[(R,H[0],H[1]|dd,1),(R,H[1],H[0]|dd,1),*[(R if t==j else Y,z,(M^z)|(dd if t==j else 0),1 if t==j else 2)for t,z in enumerate(Z)],(Y,0,M,4)]
 return [sorted({(r,c&~no)for r,c in G if c&x==x and c&~no})for G,x,no,m in raw],[m for G,x,no,m in raw]
def run(mode,sh,md,rev=False):
 root=h/f'nine_six_triple_roles_{mode}';root.mkdir(exist_ok=True);V=json.loads((h/'ten_seven_box_all.json').read_text());P0=[k for k,st in V.items()if st[0]=='open'];cts=Counter();minratio=None
 for ix,k in enumerate(P0):
  if ix%md!=sh:continue
  z=tuple(map(int,k.split()));D=z[:4];P=tuple(zip(z[4::2],z[5::2]));small=[]
  for q in ([-1] if mode=='three' else [0,1,2]):
   G,M=roles(D,P,mode,q,rev);ff=root/(k.replace(' ','_')+f'_{q}.json')
   if ff.exists():
    g=json.loads(ff.read_text());st=g['s'];w=[(i,F(v))for i,v in g['w']]
   else:
    assert not rev
    st='none'if not all(G)else 'open';w=[]
    if st=='open':
     for ww in small:
      if audit(G,M,ww)[0]>audit(G,M,ww)[1]:w,st=ww,'strict';break
    if st=='open':w,st=weight(G,M)
    ff.write_text(json.dumps(dict(s=st,w=[(i,str(v))for i,v in w]),separators=(',',':'))+'\n')
   if st=='strict':
    a,b,v=audit(G,M,w);assert a>b;small.append(w);t=F(a,b);minratio=t if minratio is None else min(minratio,t)
   if st=='none':assert not all(G)
   cts[st]+=1
  if ix%35==sh:print('true tripled-axis roles',mode,ix,cts,flush=True)
 print('PASS role census (open and missing never excluded)',mode,sh,md,rev,cts,minratio,flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),'--replay'in sys.argv)
