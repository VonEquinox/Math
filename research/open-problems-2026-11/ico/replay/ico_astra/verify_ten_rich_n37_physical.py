"""Replay ALL 639 true N=37 source orbits with permuted label and circuit order.
Select the last indexed raw representative whereas the original orbit proof
usually selected the smallest. Only final physical NONE from this changed
order is counted. 'fast' filter may be used to select the latest four easily."""
from pathlib import Path
from collections import defaultdict
import sys,subprocess,json,gzip,os
p=Path(__file__).resolve().parent/'ten_rich10';q=Path('/tmp/ico_gall30.dat').read_text().splitlines();head=q[:3+int(q[2])];sh,mo,cap=map(int,sys.argv[1:4]);G={int(i):v[0]for i,v in json.load((p/'verifiedNative37.json').open()).items()};clas=defaultdict(list)
for i,v in G.items():clas[v].append(i)
assert len(clas)==639 and len(G)==2210
D={i:(h,n,s,e)for i,h,n,s,w,e in json.load(gzip.open(p/'native.gz','rt'))if n==37};Z=[];sel=[]
for v,ids in sorted(clas.items()):
 if v%mo!=sh:continue
 i=max(ids);h,N,s,e=D[i];assert e==[2047] and h==11;S=list(map(int,s[0].split()[1:1+N]));L=list(map(int,s[-1].split()));P=[1,0]+list(range(10,1,-1));f=lambda v:sum(1<<P[t]for t in range(11)if v>>t&1);O=list(reversed(range(h)))+list(reversed(range(h,N)));A=[f(S[x])for x in O];B=[f(L[x])for x in O];g=[A.index(m^3 if bool(m&1)!=bool(m&2)else m)for m in A];u=list(map(int,s[-2].split()));u2=[u[P.index(i)]for i in range(11)]+u[11:];assert sorted(g)==list(range(N));name='cold_%d_%d_2047'%(v,i);Z.append([name+' '+str(N)+' '+' '.join(map(str,A))+' 1',' '.join(map(str,g)),'1 1 0',' '.join(map(str,u2)),' '.join(map(str,B))]);sel.append(v)
out=p/f'coldN37_rerouted_{sh}_{mo}.log';solved=set()
if out.exists():
 for line in out.open():
  q=line.split()
  if q and q[-1]=='NONE':solved.add(int(q[0].split('_')[1]))
Z=[w for v,w in zip(sel,Z)if v not in solved];print('distinct cold N37 selected',len(sel),'already',len(solved),'new',len(Z),flush=True)
with out.open('a')as f:
 for j in range(0,len(Z),3):
  arr=Z[j:j+3];subprocess.run(['/tmp/ico9sixpure/k6GraphNative10',str(cap),'8'],input='\n'.join(head+[str(len(arr))]+[u for v in arr for u in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
