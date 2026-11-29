"""Can all native failure edges lie on four out of the six K6 nodes? Real eleven-source, full 32x30 matrix. Maximize the true cone by allowing every one of the twelve directed K4 edges to be unbalanced, even though real failure support could be smaller. A certificate on this larger cone excludes all those possibilities simultaneously."""
from original_eleven_cone_game import A,B,E,h
from itertools import combinations
from pathlib import Path
from collections import Counter
import subprocess,sys,json,gzip,itertools
T=h/'nativeGraph';T.mkdir(exist_ok=True)
def faces(m,rev=False):
 H=[r for j,r in enumerate(A)if not(m>>j&1)];z=subprocess.run(['/tmp/ico_gam_dd_rank'if rev else'/tmp/ico_gam_dd'],input=str(len(H))+' '+' '.join(str(v)for r in H for v in r)+'\n',text=True,capture_output=True,check=True);nr,p,t,*L=map(int,z.stdout.split());assert len(L)==nr==len(set(L))
 alls=(1<<nr)-1;R=[sum(1<<j for j,c in enumerate(L)if c>>i&1)for i in range(32)];ff={alls}
 for b in B:
  mask=sum(1<<j for j,c in enumerate(L)if not b&c);ff|={t&mask for t in ff}
 Y=set()
 for f in ff-{0}:
  r=sum(1<<i for i,x in enumerate(R)if x&f);c=sum(1<<j for j,b in enumerate(B)if not r&b)
  if r.bit_count()>=2 and c.bit_count()>=2:Y.add((r,c))
 return sorted(Y),nr
def main():
 ed=json.load((h/'ten_nine/k6Native.json').open())['edge'];Ms={sum(1<<j for j,(a,b)in enumerate(ed)if a in S and b in S):S for S in combinations(range(6),4)};assert len(Ms)==15 and all(m.bit_count()==12 for m in Ms);H3=[list(map(int,l.split())) for l in(h/'eleven_native/H3target.dat').open()];assert len(H3)==120 and all(len(g)==30 for g in H3);m=min(Ms);assert {sum(1<<g[i]for i in range(30)if m>>i&1)for g in H3}==set(Ms);print('all 15 complete bidirected K4 target subgraphs in one H3 orbit',m,Ms[m],flush=True)
 Y,n=faces(m);print('actual Gamma potential-conflict and >=2-shores maximal envelopes',n,len(Y),flush=True);f=T/'K4.dat';f.write_text(str(len(E))+' '+' '.join(str(x)for e in E for x in e)+'\n'+str(len(Y))+' '+' '.join(str(x)for v in Y for x in v)+'\n');t=subprocess.run(['/tmp/ico9sixpure/game11',sys.argv[1]if len(sys.argv)>1 else'100000'],input=f.read_text(),text=True,capture_output=True,check=True);print(t.stdout[:400],flush=True);a=t.stdout.split()
 if a[0]!='OPEN':
  tot,v,k,*q=map(int,a[1:]);w=[(*E[i],t)for i,t in zip(q[::2],q[1::2])];assert len(w)==k and sum(t for i,j,t in w)==tot and tot>11*v and max(sum(t for i,j,t in w if r>>i&1 and s>>j&1)for r,s in Y)==v;(T/'K4w.json').write_text(json.dumps({'mask':m,'w':w,'tot':tot,'mx':v}));print('PASS all failure edges on 4 K6 nodes impossible via literal integer weight',tot,v,flush=True)
if __name__=='__main__':main()
