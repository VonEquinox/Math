"""Independent all-new proof of the extremal-intersection group, no supersets, no old weights: reconstruct every cone's ray supports by a reverse-order, rank-adjacency DD, grow rectangle intersections in ascending column order, and generate a new true integer weights certificate directly for that D. The accepted check recomputes the entire cone maximum in a representation independent of the first solver."""
from pent10_six_independent_native import *
W0={4,5,10,12,13,15,18,21,22,25}
def run(j,n,t):
 keep=[i for i,(a,b)in enumerate(E)if a]
 ds=[d for l in(M/'n6.dat').open()if(d:=tuple(map(int,l.split())))and len(set(d)&W0)in(0,5,6)];assert len(ds)==937
 exe='/tmp/ico_punc9/pentgame';c=subprocess.Popen([exe,str(t)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True);c.stdin.write(str(len(keep))+' '+' '.join(str(x)for i in keep for x in E[i])+'\n');dest=Y/f'extremal{j}.log';past={int(x[1])for l in dest.open()if(x:=l.split())and x[0]=='STRICT'}if dest.exists()else set()
 with dest.open('a')as of:
  for i in range(j,len(ds),n):
   if i in past:continue
   R,nr=faces(ds[i]);r=sorted(R,reverse=True);c.stdin.write(str(len(r))+' '+' '.join(str(v)for a in r for v in a)+'\n');c.stdin.flush();z=c.stdout.readline().split();assert z
   if z[0]=='OPEN':print('MISS',i,flush=True,file=of);continue
   tot,mx,N,*w=map(int,z[1:]);X=[(*E[keep[u]],v)for u,v in zip(w[::2],w[1::2])];assert tot==sum(v for _,_,v in X)and mx==max(sum(v for a,b,v in X if (1<<a)&r and(1<<b)&s)for r,s in R)and tot>10*mx
   print('STRICT',i,tot,mx,*w,flush=True,file=of)
 c.stdin.close();assert c.wait()==0
if __name__=='__main__':run(*map(int,sys.argv[1:]))
