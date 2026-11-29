"""All actual p-cut simple graphs after the total-deficit-two pure-unit and simple-cut theorems.
Warm floating LP may suggest integer rays. Output only strict integer evaluations or explicit unclosed cases.
Independent native regeneration of every query needed before full result."""
from near_dual import *
def pure_profile(m):
 non=[t for t in units if groups[t][2]!=(0,0,0,0,0,1,1)];s=[]
 for cut in it.combinations(range(6+m+5),5):
  a=tuple(y-x-1 for x,y in zip((-1,)+cut,cut+(6+m+5,)));sel=[(t,q)for t,q in zip(non,a)if q]
  net=(21-m)*np.array(cw[0])-11*score+sum(q*groups[t][3]for t,q in sel)
  if sum(max(0,-c)for c in net)<=2:s.append((net,sel))
 return s
def inc_possible(f,z,aa,bb,net):
 n=(V[aa].bit_count()==1)+(V[bb].bit_count()==1)
 if not n:return False
 if min(z)<0 or (n==1 and(z[0]or z[1]>=6))or(n==2 and z[0]>=2):return False
 # center capacity, all true noncuts phi <= 10
 p=21-len(f);u,v=V[aa],V[bb];target=(u,v)
 for i in range(7):
  d=6-sum(bool(e>>i&1)for e in f);s=1<<i;dc=target.count(s);b=sum(h!=s and (h.bit_count()==1 or h.bit_count()==2 and bool(h&s))for h in target)
  if 7*d<6*p-83-5*dc-b:return False
 return True
def main():
 m=int(sys.argv[1]);stem=Path(sys.argv[2]);PFS=pure_profile(m);gs=graphreps(m);q=6+m;C=collections.Counter()
 print('fixed cuts',21-m,'all graph orbits',len(gs),'profile after global pure + simple restrictions',len(PFS),flush=True)
 cert=open(str(stem)+'-rays.jsonl','w');rem=open(str(stem)+'-live.tsv','w');allf=open(str(stem)+'-all.tsv','w')
 rg=range(len(gs)) if len(sys.argv)<=3 else range(int(sys.argv[3]),min(len(gs),int(sys.argv[4])+1))
 for i in rg:
  f,G=gs[i];ww=patterns(G);base=np.array([sum((int(e)&s).bit_count()==1 for e in E if e not in f)for s in V]);r0=11-base;c0=collections.Counter()
  for idx,(net,sel)in enumerate(PFS):
   pending={};ids,num=zip(*sel)
   for a,b,o in ww:
    z=net+np.bincount(lev[[a,b]],minlength=3)
    if not inc_possible(f,z,a,b,net):continue
    eq=np.isin(lev,np.flatnonzero(z==0));eq[[a,b]]=True;pending[a,b]=eq;print(i,idx,V[a],V[b],file=allf)
   c0['eligible']+=len(pending)
   if ids not in LPcache:LPcache[ids]=Mod(ids)
   h=LPcache[ids]
   while pending:
    (a,b),eq=next(iter(pending.items()));r=r0.copy();r[a]-=1;r[b]-=1;res=h.separate(r,num,eq)
    if res is None:print(i,idx,V[a],V[b],file=rem);c0['pending']+=1;del pending[a,b];continue
    y,M=res;are=y<0;margin=int(r0@y-M);killed=[(s,t)for(s,t),e in pending.items() if not np.any(are&~e)and margin-y[s]-y[t]>0];assert(a,b)in killed
    cert.write(json.dumps([i,idx,list(map(int,f)),sel,y.astype(int).tolist(),killed])+'\n');c0['ray']+=1;c0['closed']+=len(killed)
    for k in killed:del pending[k]
  cert.flush();allf.flush();rem.flush();C.update(c0);print('graph',i,'missing',tuple(map(int,f)),dict(c0),flush=True)
 print('INITIAL_CENSUS_DONE',dict(C),flush=True)
if __name__=='__main__':main()
