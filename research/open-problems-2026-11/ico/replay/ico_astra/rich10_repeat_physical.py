"""Rebuild true source requirements on the already exhaustively listed high classes with both a new slot permutation and a differently ordered list of circuits. Uses unshared-output fixed-status geometry rather than previous source-ordered results. Only the terminal NONE qualifies; compare all 35 certified primary results separately."""
import os,sys,json,gzip,subprocess
from pathlib import Path
p=Path(__file__).resolve().parent/'ten_rich10';H0=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H0[:3+int(H0[2])];j,sh,n0,cap=map(int,sys.argv[1:]);Y=json.load(gzip.open(p/'native.gz','rt'));out=p/f'repeatPhysicalN{n0}_{j}.log'
with out.open('w')as f:
 for i,h,n,v,w,e in Y:
  if n!=n0 or i%sh!=j:continue
  assert h==11;S=list(map(int,v[0].split()[1:1+n]));side=list(map(int,v[-1].split()));perm=[1,0]+list(range(10,1,-1));M=lambda m:sum(1<<perm[t]for t in range(11)if m>>t&1);order=list(reversed(range(h)))+list(reversed(range(h,n)));C=[M(S[k])for k in order];si=[M(side[k])for k in order];gs=[C.index(m^3 if bool(m&1)!=bool(m&2)else m)for m in C];U=list(map(int,v[-2].split()));G=[U[perm.index(t)]for t in range(11)];R=U[11:];assert sorted(gs)==list(range(n));tag=f'revR_{i}_2047';z=[f'{tag} {n} '+ ' '.join(map(str,C))+' 1',' '.join(map(str,gs)),'1 1 0',' '.join(map(str,G+R)),' '.join(map(str,si))];subprocess.run(['/tmp/ico9sixpure/fixedStatusNative10',str(cap),'8'],text=True,input='\n'.join(H+['1',*z])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
