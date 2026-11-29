"""Actual all-30 P constraints, no unverified completion of a branch. Data rows are the true rank matroid and all true positive supports of the nine-ray Ferrers class; only extra source-rank table enlarged from 256 to 512, nothing assumes m=8 in the incidence/height/fibre constraints."""
from pathlib import Path
from nine_53_arith import J,Z
from itertools import combinations
import os,subprocess,sys,time
h=Path(__file__).resolve().parent;D=h/'nine_two_rich'
def main(k,step,lim):
 while not(D/'reduced.log').exists()or 'PASS'not in(D/'reduced.log').read_text():time.sleep(1)
 if not Path('/tmp/ico_9rich53_opp').exists():
  s=(h/'gale_eightP_ten.cpp').read_text().replace('for(int a=0;a<=dif&&(!a||sz(c[0])>1)&&!yes&&!timeout0;a++)','for(int a=0;a==0;a++)').replace('chosen[t0]=a;fill(srcImage','assert(a==0&&t0==0);allowed[1]=bit(1);for(int u=2;u<N;u++)allowed[u]&=~bit(1);chosen[t0]=a;fill(srcImage');assert s.count('ranks[256]')==1;s=s.replace('ranks[256]','ranks[512]');f=D/f'run_{k}.cpp';f.write_text(s);e=Path(f'/tmp/ico_9disj_{k}');subprocess.run(['g++','-O3','-std=c++17','-I',h,f,'-o',e],check=True);os.replace(e,'/tmp/ico_9rich53_opp')
 tr=list(combinations(range(9),3));rank={}
 for ix,l in enumerate((D/'rankcharts.dat').open()):
  x=list(map(int,l.split()));ind=[sum(1<<a for a in T)for v,T in zip(x[2:],tr)if v];assert len(x)==86;rank[ix]=[3 if any(not(q&~u)for q in ind)else min(2,u.bit_count())for u in range(512)]
 hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];dest=D/f'fiveThreeAnti_{k}.log';done={int(l.split()[0].split('_')[1])for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set();B=[];env=dict(os.environ,ICO_MINFAILED='10')
 def emit(f):
  if B:
   s='\n'.join(hd+[str(len(B))]+[l for u in B for l in u])+'\n';subprocess.run(['/tmp/ico_9rich53_opp',str(lim),'8'],input=s,text=True,stdout=f,env=env,check=True);B.clear()
 with dest.open('a')as fo:
  for l in(D/'reduced.dat').open():
   r=l.split();ix,ci,dec,z=map(int,r[:4]);M=r[4];N,hs=map(int,r[5:7]);
   if ix%step!=k or ix in done or ix not in J:continue
   C=sorted(map(int,r[7:]),key=lambda a:(a.bit_count(),a));assert len(set(C))==len(C)==N and N<=64 and hs>=10 and z<=2;grp=[i//2 for i,v in enumerate(M)for _ in range(ord(v)-97)];five=max(Z[ci],key=len);light=[v for v in C if v.bit_count()<=3 and not(v.bit_count()==3 and all(grp[j]in five for j in range(11)if v>>j&1))];assert len(light)==2;C=light+[v for v in C if v not in light];idx={v:i for i,v in enumerate(C)};G=[-1]*z;pairs=[]
   for i,v in enumerate(M):
    w=ord(v)-97;b=len(G);pairs+=list(combinations(range(b,b+w),2));G.extend([i//2]*w)
   assert len(G)==11;perms=[[idx[s^((1<<a)|(1<<b))if(s>>a^s>>b)&1 else s]for s in C]for a,b in pairs]
   B.append([f'nineD_{ix} {N} '+' '.join(map(str,C))+f' {len(perms)}',*[' '.join(map(str,v))for v in perms],str(len(pairs))+' '+' '.join(str(v)for v in sum((list(z)for z in pairs),[])),' '.join(map(str,G+rank[ci]))]);
   if len(B)==3:emit(fo)
  emit(fo)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
