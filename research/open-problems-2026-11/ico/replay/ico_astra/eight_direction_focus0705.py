"""Track deterministic disjoint shards of a still-growing exact reduced file. Run --cap controls only claimed COMPLETE/NONE results; OPEN is not proof."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,time,subprocess,os
def main(k,m,cap):
 h=Path(__file__).resolve().parent;tri=list(combinations(range(8),3));rank={}
 for l in(h/'eight_sign_three.dat').read_text().splitlines():
  z=list(map(int,l.split()));chi=z[5:];assert len(chi)==56;ind=[sum(1<<a for a in tri[j])for j,t in enumerate(chi)if t];rank[z[0]]=[3 if any(not(v&~a)for v in ind)else min(2,a.bit_count())for a in range(256)]
 hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];env=dict(os.environ,ICO_MINFAILED='10');out=h/f'eight_geometry_focus0705_{k}.log';only={int(t)for t in(h/'eight_0705_remaining.dat').read_text().split()};batch=[];done=set()
 if out.exists():done={int(l.split()[0].split('_')[1])for l in out.read_text().splitlines()if l.split()and l.split()[0].startswith('eightr_')}
 def flush(f):
  if not batch:return
  s='\n'.join(hd+[str(len(batch))]+[ll for e in batch for ll in e])+'\n';subprocess.run(['/tmp/ico_8ten',str(cap),'8'],input=s,text=True,stdout=f,env=env,check=True);batch.clear()
 with (h/'eight_reduced_30.dat').open()as r,out.open('a')as f:
  while True:
   p=r.tell();l=r.readline()
   if not l.endswith('\n'):
    r.seek(p);flush(f)
    if (h/'eight_reduce_30.log').exists()and 'PASS' in(h/'eight_reduce_30.log').read_text():break
    time.sleep(1);continue
   v=l.split();i,ci,z=map(int,v[:3]);bits=v[3];n,sh=map(int,v[4:6]);
   if i%m!=k or i in done or i not in only:continue
   C=sorted(map(int,v[6:]),key=lambda a:(a.bit_count(),a));assert len(C)==n==len(set(C))and n<=64;idx={s:j for j,s in enumerate(C)};gs=[-1]*z;pp=z;pr=[]
   for j,u in enumerate(bits):
    b=ord(u)-97;pr+=list(combinations(range(pp,pp+b),2));pp+=b;gs.extend([j//2]*b)
   assert len(gs)==11
   perms=[[idx[s^((1<<a)|(1<<b))if (s>>a^s>>b)&1 else s]for s in C]for a,b in pr]
   ee=[f'eightr_{i} {n} '+' '.join(map(str,C))+f' {len(perms)}',*[' '.join(map(str,u))for u in perms],str(len(pr))+' '+' '.join(str(v)for e in pr for v in e),' '.join(map(str,gs+rank[ci]))];batch.append(ee)
   if len(batch)==3:flush(f)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
