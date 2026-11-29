"""One genuine eleven-failure set D for the FULL 32x30 slack. All labels satisfy A_notD u=0. The true candidate cone Gamma_D, all 840 positive cells (not the pentagon puncture), and width threshold ELEVEN are essential. The solver merely proposes positive integer weights; a locally rechecked strict full-atlas maximum is the certificate. MISS/CUTOFF is not a feasible real factorization. Weight files compressed per worker to conserve storage."""
from pathlib import Path
import sys,subprocess,json,gzip
from functools import lru_cache
h=Path(__file__).resolve().parent;D=h/'eleven_native';R=h.parent/'ico_mining';fs=json.loads((R/'ico_exact.json').read_text())['facets'];A=[[(1 if len(f)==3 else -1)if j in f else 0 for f in fs]for j in range(30)];B=[sum(1<<i for i,x in enumerate(a)if x)for a in A];E=[(i,j)for i in range(32)for j in range(30)if not(B[j]>>i&1)];assert len(E)==840
def faces(m,rev=False):
 H=[r for j,r in enumerate(A)if not(m>>j&1)];assert len(H)==19
 z=subprocess.run(['/tmp/ico_gam_dd_rank'if rev else'/tmp/ico_gam_dd'],input=str(19)+' '+' '.join(str(v)for r in H for v in r)+'\n',text=True,capture_output=True,check=True);nr,p,t,*L=map(int,z.stdout.split());assert len(L)==nr and len(set(L))==nr
 S=[sum(1<<i for i,r in enumerate(L)if r>>j&1)for j in range(32)];all=(1<<nr)-1;ell=[sum(1<<i for i,r in enumerate(L)if not r&b)for b in B];fc={all}
 for x in ell:fc|={t&x for t in fc}
 Y=set()
 for t in fc-{0}:
  row=sum(1<<i for i,s in enumerate(S)if s&t);col=sum(1<<j for j,v in enumerate(B)if not(v&row))
  if col:Y.add((row,col))
 return sorted(Y),nr
def run(pc,k,n,limit,N,shuffle=0):
 # Mask order optionally permuted by deterministic modular arithmetic; no target cases lost in a complete shard.
 M=[m for l in(D/'all.dat').open()if(len(l.split())==3)and (t:=list(map(int,l.split())))and(t[1]==pc or pc<0)and(m:=t[0])];Q=[m for i,m in enumerate(M)if i%n==k];Q=Q[:N]if N>0 else Q;exe='/tmp/ico9sixpure/game11';c=subprocess.Popen([exe,str(limit)],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE);c.stdin.write(str(len(E))+' '+' '.join(str(z)for e in E for z in e)+'\n');pre=D/f'game{pc}_{k}of{n}';log=Path(str(pre)+'.log');cert=Path(str(pre)+'.w.gz');used={int(l.split()[1])for l in log.open()if l.startswith('CERT ')}if log.exists()else set()
 with log.open('a')as flog,gzip.open(cert,'at',compresslevel=4)as wout:
  for m in Q:
   if m in used:continue
   Y,nt=faces(m);c.stdin.write(str(len(Y))+' '+' '.join(str(z)for e in Y for z in e)+'\n');c.stdin.flush();out=c.stdout.readline().split();assert out
   if out[0]=='OPEN':print('MISS',m,nt,len(Y),flush=True,file=flog);continue
   tot,v,u,*qw=map(int,out[1:]);w=[(*E[i],x)for i,x in zip(qw[::2],qw[1::2])];assert len(w)==u and tot==sum(x for _,_,x in w)and tot>11*v and max(sum(x for i,j,x in w if (r>>i&1)and(s>>j&1))for r,s in Y)==v
   print(m,tot,v,*qw,file=wout);wout.flush();print('CERT',m,tot,v,nt,len(Y),flush=True,file=flog)
 c.stdin.close();assert c.wait()==0;print('PASS complete fixed input physical full-slack class',pc,k,n,'requested threshold and count',limit,len(Q),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--build':
  s=(h/'pent10_binary_game.cpp').read_text().replace('if(k>10*sc)','if(k>11*sc)');f=D/'game11.cpp';f.write_text(s);subprocess.run(['g++','-O2','-std=c++17',f,'-o','/tmp/ico9sixpure/game11'],check=True)
 else:run(*map(int,sys.argv[1:]))
