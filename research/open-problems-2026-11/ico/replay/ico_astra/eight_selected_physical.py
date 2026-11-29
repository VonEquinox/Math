from pathlib import Path
from itertools import combinations
import sys,subprocess,os
h=Path(__file__).resolve().parent

def data(I):
 tr=list(combinations(range(8),3));rank={}
 for l in(h/'eight_sign_three.dat').read_text().splitlines():
  z=list(map(int,l.split()));ind=[sum(1<<a for a in tr[j])for j,t in enumerate(z[5:])if t];rank[z[0]]=[3 if any(not(q&~a)for q in ind)else min(2,a.bit_count())for a in range(256)]
 hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];out=[]
 for l in(h/'eight_reduced_30.dat').read_text().splitlines():
  v=l.split();i,ci,z=map(int,v[:3]);
  if i not in I:continue
  bits=v[3];n,sh=map(int,v[4:6]);C=sorted(map(int,v[6:]),key=lambda a:(a.bit_count(),a));assert len(C)==n==len(set(C))and n<=64;ix={s:j for j,s in enumerate(C)};gs=[-1]*z;p=z;pr=[]
  for j,x in enumerate(bits):
   b=ord(x)-97;pr.extend(combinations(range(p,p+b),2));p+=b;gs.extend([j//2]*b)
  perms=[[ix[s^((1<<a)|(1<<b))if(s>>a^s>>b)&1 else s]for s in C]for a,b in pr];out+= [f'eightr_{i} {n} '+' '.join(map(str,C))+f' {len(perms)}',*[' '.join(map(str,k))for k in perms],str(len(pr))+' '+' '.join(str(q)for e in pr for q in e),' '.join(map(str,gs+rank[ci]))]
 return '\n'.join(hd+[str(len(I))]+out)+'\n'
if __name__=='__main__':
 cap=int(sys.argv[1]);I=set(map(int,sys.argv[2:]));proc=subprocess.run(['/tmp/ico_8phys',str(cap),'8'],input=data(I),text=True,cwd=h,env=dict(os.environ,ICO_MINFAILED='10'));raise SystemExit(proc.returncode)
