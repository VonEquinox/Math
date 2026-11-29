"""A positive native pair of opposite source slots is genuinely mandatory if h=11, but its true residual need NOT have kernel equal to the one-dimensional source span. Distinguish mandatory placement from full-circuit-plane/sign claims. Anchor this pair at one physical vertex, require all eleven true placements and continue dual-direction complete matching; all target vertices interchangeable."""
import subprocess,json,gzip,sys,os
from pathlib import Path
h=Path(__file__).resolve().parent;D=Path('/tmp/ico9sixpure')
def build():
 s=(D/'reverseNative.cpp').read_text();old='(mustNative&bit(s))&&(row[v]&~carrier[s])';assert s.count(old)==1;s=s.replace(old,'(mustNative&bit(s))&&sz(c[s])==3&&(row[v]&~carrier[s])')
 old='if(row[v]&~carrier[j])allowed[j]';assert s.count(old)==1;s=s.replace(old,'if(sz(c[j])==3&&(row[v]&~carrier[j]))allowed[j]')
 s=s.replace('int j=__builtin_ctzll(x),p=signedSide[j],m=', 'int j=__builtin_ctzll(x);if(sz(c[j])<3)continue;int p=signedSide[j],m=')
 s=s.replace('if(!(mustNative&bit(j)))continue;assert(sign>0','if(!(mustNative&bit(j))||sz(c[j])<3)continue;assert(sign>0')
 a=s.index('for(int a=anc;a==anc&&!yes&&!timeout0;a++)');s=s[:a]+'''for(M z=mustNative;z;z&=z-1){int s=__builtin_ctzll(z);if(sz(c[s])==2){anc=s;break;}}'''+s[a:]
 s=s.replace('#include <bits/stdc++.h>','\n'.join('#include <'+t+'>' for t in 'vector algorithm array numeric cstdint map set unordered_map iostream fstream string cstdlib cmath ctime limits cassert iterator tuple deque queue sstream cstring functional cstdio climits'.split()));p=D/'pairNative.cpp';p.write_text(s);subprocess.run(['g++','-O1','-std=c++17','-I',h,p,'-o',D/'pairNative'],check=True)
def run(o,j,n,cap):
 from nine_seven_physical import O
 if o==9:O=h/'nine_nondouble'
 N=json.load(gzip.open(O/f'input{o}.json.gz','rt'));Q=[]
 for w in N:
  a,m,NC=w[:3];t=w[4].split();C=list(map(int,t[2:2+NC]));sh=[i for i,c in enumerate(C)if c.bit_count()<=3];T=[i for i in sh if C[i].bit_count()==3];S=[i for i in sh if C[i].bit_count()==2]
  if len(sh)!=11 or not S:continue
  assert m==sum(1<<u for u in T)
  # Preserve original external key to avoid mismatched m ledger, but give augmented genuine set to solver
  sid=f'sev{o}_{a}_{sum(1<<u for u in sh)}';Q.append((a,sid,w))
 Q=[w for idx,w in enumerate(Q)if idx%n==j];Q.sort(key=lambda v:(v[2][2],v[0]));fn=O/f'phys{o}_pair{j}.log'
 H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];complete={l.split()[0]for l in fn.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if fn.exists()else set()
 with fn.open('a')as f:
  for a in range(0,len(Q),6):
   block=Q[a:a+6];lines=[];IDS={}
   for _,t,r in block:
    original=r[4].split()[0]
    if original in complete:continue
    v=r[4:];v[0]=t+' '+v[0].split(maxsplit=1)[1];IDS[t]=original;lines+=v
   if not IDS:continue
   s='\n'.join(H+[str(len(IDS))]+lines)+'\n';p=subprocess.run([D/'pairNative',str(cap),'8'],input=s,text=True,check=True,stdout=subprocess.PIPE,env=dict(os.environ,ICO_MINFAILED='11'))
   for l in p.stdout.splitlines():
    if l.split()and l.split()[0]in IDS:
     a,b=l.split(maxsplit=1);print(IDS[a],b,flush=True,file=f)
if __name__=='__main__':
 if len(sys.argv)==1:build()
 else:run(*map(int,sys.argv[1:]))
