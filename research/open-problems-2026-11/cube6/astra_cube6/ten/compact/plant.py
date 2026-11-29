"""Synthetic positive controls: all native columns and cut graph unknown. Target equal to the full positive body, not a putative 10-cover."""
from pathlib import Path
import random,itertools,collections,subprocess,json,argparse
P=Path(__file__).resolve().parent
ns={'__file__':str(P/'run_global.py')};exec((P/'run_global.py').read_text().split('ap=argparse.ArgumentParser();')[0],ns)
v,raw,plans,body=(ns[k]for k in('V','raw','plans','body'));r=random.Random(20261129)
by=[list(g)for _,g in itertools.groupby(raw,key=lambda z:tuple(sorted(z[2:-1])))];lookup={tuple(z[2:-1]):z for z in raw}
def graph(deg):
 d=deg.copy();ed=[]
 if min(d)<0 or max(d)>6 or sum(d)%2:return
 while any(d):
  s=sorted(range(7),key=lambda i:(d[i],r.random()),reverse=True);i=s[0];k=d[i];d[i]=0
  if k>6:return
  for j in s[1:1+k]:
   if d[j]<=0:return
   d[j]-=1;ed.append((i,j))
 return ed
def plant(p,n=2):
 out=list();ps=plans(p);rw=list(range(len(ps)));r.shuffle(rw)
 for idx in rw:
  q=ps[idx];ne=sum(c*f[0]for c,f in zip(q,ns['C']))-70
  for attempt in range(3000):
   atoms=[];cost=[0]*7;gamma=collections.Counter()
   for j,c in enumerate(q[:-1]):
    for k in range(c):
     pool=r.sample(by[j],min(len(by[j]),20));ts=[]
     for a in pool:
      z=a[2:-1];gm=tuple(i for i,b in enumerate(z)if b%2)
      if gamma[gm]>=2:continue
      z0=sum(cost[i]for i,b in enumerate(z)if b==1);ts.append((r.uniform(0,8)+z0, a,gm))
     if not ts:break
     _,a,gm=min(ts);atoms.append(a);gamma[gm]+=1
     for i,b in enumerate(a[2:-1]):cost[i]+=int(b==1)
    else:continue
    break
   if len(atoms)!=25-p:continue
   ex=r.randrange(7)if ne else -1
   ed=graph([10+(i==ex)-c for i,c in enumerate(cost)])
   if ed is None:continue
   assert len(ed)==p
   edge=[lookup[tuple(int(i in ij)for i in range(7))]for ij in ed];y=atoms+edge
   desc=[[0]*120 for i in range(7)]
   for j,bb in enumerate(by):
    for a in y:
     if a not in bb:continue
     for i,b in enumerate(a[2:-1]):
      if j==11:desc[i][0]+=int(b==1)
      else:desc[i][1+9*j+4+b]+=1
   order=sorted(range(7),key=lambda i:(int(i==ex),desc[i]),reverse=True)
   x=[lookup[tuple(a[2+i]for i in order)]for a in y];hits=[sum((a[-1]>>j)&1 for a in x)for j in range(63)]
   assert min(hits)>=1
   out.append((p,idx,q,[a[0]for a in x],hits));break
  if len(out)==n:return out
 assert False,(p,len(out))
def chk(inp):
 p,idx,q,ids,hits=inp
 assert hits==[sum((raw[i][-1]>>j)&1 for i in ids)for j in range(63)] and len(set(i for i in ids if i>=1946))==p
 head=f'0 {p} 25 1967 0 1 2 3 4 5 6\n'+' '.join(map(str,hits))+'\n'
 args=[str(P/'global2'),'/dev/stdin','6','200000','-',','.join(map(str,q)),','.join(map(str,ids))]
 z=subprocess.run(args,input=head+body,text=True,capture_output=True);assert z.returncode==0,(z.stderr,inp);print(p,idx,min(hits),max(hits),z.stdout.strip(),flush=True)
 return head
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--create',action='store_true');ap.add_argument('--full',type=int,default=-1);a=ap.parse_args()
 path=P/'planted.json'
 if a.create:path.write_text(json.dumps(sum((plant(p,1)for p in (7,8,9,10,11)),[])))
 xs=json.loads(path.read_text())
 for i,x in enumerate(xs):
  head=chk(x)
  if a.full==i:
   z=subprocess.run([str(P/'global2'),'/dev/stdin','6','1000000','-',','.join(map(str,x[2]))],input=head+body,text=True,capture_output=True);print(z.stdout,flush=True)
