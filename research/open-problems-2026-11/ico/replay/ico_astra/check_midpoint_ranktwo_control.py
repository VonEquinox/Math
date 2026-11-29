"""Width 31/33 *exact full-matrix* midpoint rank-two controls. Split one ordinary column/row factor with a paired-axis-dependent scalar."""
from even_rank_two_sat import *
from even_rank_one import road,vc
from residual_screen import div
from construct_ico import U,add
from fractions import Fraction
import subprocess as sp
def control(s,k):
 P=[road,vc][s];S=load(False)
 # Full matrix normalized to facet height 1.
 from reflection_search import F,fs
 S=[[div(x,F[f][1])for x in r]for f,r in zip(fs,S)]
 fac=[([S[i][j]for i in range(32)],[U if j==h else O for h in range(30)])for j in range(30)]if s==0 else[([U if i==h else O for h in range(32)],list(S[i]))for i in range(32)]
 x,y=fac.pop();pairset=[{0,3}, {1,5}][:k];at={u:i for i,p in enumerate(P)for u in p};two=(Fraction(1,2),0)
 h=[O if at[i]in pairset[0]else U if k==2 and at[i]in pairset[1]else two for i in range([32,30][s])]
 if s==0:fac.extend([([mul(v,t)for v,t in zip(x,h)],y),([mul(v,sub(U,t))for v,t in zip(x,h)],y)])
 else:fac.extend([(x,[mul(v,t)for v,t in zip(y,h)]),(x,[mul(v,sub(U,t))for v,t in zip(y,h)])])
 for i in range(32):
  for j in range(30):
   z=O
   for a,b in fac:z=add(z,mul(a[i],b[j]))
   assert z==S[i][j]
 rr=[];types=[];limit=[(1<<i)|(1<<j)for i,j in P];sn=[sum(1<<j for j,v in enumerate(r)if v!=O)for r in S]
 for aa,bb in fac:
  a=sum(1<<i for i,v in enumerate(aa)if v!=O);b=sum(1<<j for j,v in enumerate(bb)if v!=O);z={i for i,h in enumerate(limit)if not ((b if s else a)&h)};assert not z or z in pairset;types.append(pairset.index(z)if z else -1);na=sum(limit[i]for i in z);a=sum(1<<i for i,q in enumerate(sn)if (s==1 or not(na>>i&1))and q&b==b);b=(1<<30)-1
  if s:b&=~na
  for i in range(32):
   if a>>i&1:b&=sn[i]
  rr.append((a,b))
 w=len(rr);an=anchors(list(range(len(E))),11);left=set(range(w));perm=[]
 for xx in an:
  i,j=E[xx];l=min(l for l in left if rr[l][0]>>i&1 and rr[l][1]>>j&1);perm.append(l);left.remove(l)
 perm+=sorted(left,key=lambda l:tuple(bool(rr[l][0]>>i&1)for i in range(32)));path=f'/tmp/ico_rank2_control{s}{k}.cnf';aug(path,s,k,'sparse',w);q=[]
 for l,h in enumerate(perm):
  a,b=rr[h];q.extend((1+i*w+l)*(1 if a>>i&1 else -1)for i in range(32));q.extend((1+(32+j)*w+l)*(1 if b>>j&1 else -1)for j in range(30))
 for i in range(len(P)):
  for h in range(k):q.append((62*w+len(E)*w+1+i*k+h)*(1 if i in pairset[h]else -1))
 for l,j in enumerate(perm):
  for h in range(k):q.append((62*w+len(E)*w+len(P)*k+1+l*k+h)*(1 if types[j]==h else -1))
 head,rw=Path(path).read_bytes().split(b'\n',1);n,c=map(int,head.split()[2:]);Path(path).write_bytes(f'p cnf {n} {c+len(q)}\n'.encode()+rw+b''.join(f'{z} 0\n'.encode()for z in q));sol=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';ret=sp.run([str(sol),'-q',path],capture_output=True);assert ret.returncode==10;print('PASS',s,k,'true exact width',w,'opposite-midpoint rank 2, all 960 identities, controlled rectangle pattern/endpoint classes SAT',flush=True)
if __name__=='__main__':
 for i in range(2):
  for j in (1,2):control(i,j)
