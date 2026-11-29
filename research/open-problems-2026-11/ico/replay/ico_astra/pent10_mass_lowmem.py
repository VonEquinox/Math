"""Bounded-memory implementation of the native six-orbit mass quota pass; consumes identical frozen template file and orbit/coverage manifests. No NumPy/SciPy in the read-only quota worker. All integer inequalities are rechecked explicitly after exact rank-one rectangle support enumeration."""
from pathlib import Path
import sys,json,subprocess,time
h=Path(__file__).resolve().parent;D=h/'pent10_fivefour/mass';raw=json.loads((h.parent/'ico_mining/ico_exact.json').read_text());fs=raw['facets'];F=set(fs[0]);A=[[((1 if len(f)==3 else -1)if j in f else 0)for f in fs]for j in range(30)];B=[sum((1<<i)for i,x in enumerate(z)if x)for z in A]
def catalog(d):
 H=[r for j,r in enumerate(A)if j not in(F|set(d))];z=subprocess.run(['/tmp/ico_gam_dd'],input=' '.join(map(str,[len(H),*(x for r in H for x in r)]))+'\n',capture_output=True,text=True,check=True);n,m,t,*L=map(int,z.stdout.split());assert len(L)==n and 1 in L;L=[r for r in L if r!=1];M=[sum(1<<i for i,r in enumerate(L)if r>>j&1)for j in range(32)];m=(1<<len(L))-1
 Z=[]
 for x in B:
  t=m
  while x:
   v=x&-x;x-=v;t&=~M[v.bit_length()-1]
  Z.append(t)
 seen={m};todo=[m];Y=set()
 while todo:
  x=todo.pop()
  for w in Z:
   t=x&w
   if not t or t in seen:continue
   seen.add(t);todo.append(t);r=sum(1<<i for i,e in enumerate(M)if e&t);c=sum(1<<j for j,b in enumerate(B)if not(b&r));assert c;Y.add((r,c))
 return sorted(Y),len(L)
def run(k,end):
 L=[tuple(map(int,l.split()))for l in(D/'n6.dat').open()];Z=set(map(int,(D/'skip6.dat').read_text().split()));fl=D/f'result_n6_{k}of2.log';done={int(i.split()[1])for i in fl.open()if i.startswith(('OPEN ','COVER '))};fr=(D/'templates.dat').open();n=int(fr.readline());off=[]
 while True:
  t=fr.tell();w=fr.readline()
  if not w:break
  off.append(t)
 assert len(off)==n;c=subprocess.Popen(['/tmp/ico_punc9/massSmall',D/'templates.dat'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True);ct=0
 with fl.open('a')as f:
  for i in range(k,len(L),2):
   if i in Z or i in done:continue
   if ct>=end:break
   ct+=1;Y,nr=catalog(L[i]);c.stdin.write(str(len(Y))+' '+' '.join(str(z)for u in Y for z in u)+'\n');c.stdin.flush();j=int(c.stdout.readline())
   if j<0:print('OPEN',i,len(Y),flush=True,file=f);continue
   fr.seek(off[j]);num,*w=map(int,fr.readline().split());G=list(zip(w[::3],w[1::3],w[2::3]));assert len(G)==num;on=sum(x for a,b,x in G);mx=max(sum(x for a,b,x in G if(r>>a&1)and(s>>b&1))for r,s in Y);assert on>10*mx
   print('COVER',i,j,on,mx,nr,len(Y),flush=True,file=f)
 c.stdin.close();assert c.wait()==0;print('completed restartable quota batch',ct,flush=True)
 if ct<end:sys.exit(21)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
