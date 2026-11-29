from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
h=Path(__file__).resolve().parent
def seed():
 hdr=Path('/tmp/ico_gall30.dat').read_text().splitlines();hdr=hdr[:3+int(hdr[2])];tri=list(combinations(range(7),3));classes={}
 for l in (h/'seven_projective_sign_types.dat').read_text().splitlines():
  r=list(map(int,l.split()));A=r[5:];assert len(A)==35;cls=r[0];rr=[]
  for a in range(128):
   n=a.bit_count();rr.append(3 if any(t and all(a>>x&1 for x in tri[i])for i,t in enumerate(A))else min(2,n))
  classes[cls]=rr
 D=Counter();files={}
 for l in (h/'seven_reduced_30.dat').read_text().splitlines():
  ii,ci,z,m,N,ns,*cc=l.split();id,ci,z,N,ns=map(int,(ii,ci,z,N,ns));C=sorted(map(int,cc),key=lambda x:(x.bit_count(),x));assert len(C)==N==len(set(C));idx={s:i for i,s in enumerate(C)};g=[-1]*z;p=z;pr=[]
  for i,x in enumerate(m):
   x=ord(x)-97;pr.extend(combinations(range(p,p+x),2));p+=x;g.extend([i//2]*x)
  assert p==11;perms=[]
  for a,b in pr:perms.append([idx[s^((1<<a)|(1<<b)) if (s>>a^s>>b)&1 else s]for s in C])
  entries=[f'sevenr_{id} {N} '+' '.join(map(str,C))+f' {len(perms)}',*[' '.join(map(str,t))for t in perms],str(len(pr))+' '+' '.join(str(k)for t in pr for k in t),' '.join(map(str,g+classes[ci]))]
  target=(N,id%3);files.setdefault(target,[]).append(entries);D[N]+=1
 for (N,ix),rows in files.items():Path(f'/tmp/ico_7s_{N}_{ix}.dat').write_text('\n'.join(hdr+[str(len(rows))]+[l for row in rows for l in row])+'\n')
 print('PASS prepared actual 7-direction 11-slot source ranks, by N',dict(sorted(D.items())),flush=True)
if __name__=='__main__':seed()
