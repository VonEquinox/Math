#!/usr/bin/env python3
"""Filter all exact degree/profile input *before* HiGHS, using single allowed deficit 12,14,15.
No reliability of float LP is assumed. All candidate records use exact per-column-rechecked weights."""
from pathlib import Path
import os,sys,struct,collections,subprocess
A,B,O=map(lambda s:Path(s).resolve(),sys.argv[1:4]);O.mkdir(parents=True,exist_ok=True)
for fn in ('nonedge.bin','six10.graphs','six10.parts','six10.cols','typeops'):
 if not (O/fn).exists():(O/fn).symlink_to(A/fn)
c=open(A/'nonedge.bin','rb').read();cols=struct.unpack('<'+'Q'*(len(c)//8),c);S=[s for s in range(1,128) if s.bit_count()<=3];layers=[sum(1<<i for i,x in enumerate(S) if x.bit_count()==k) for k in (1,2,3)]
unit=lambda v: 60-sum(a*(v&l).bit_count() for a,l in zip((10,2,1),layers))
ok={j for j,c in enumerate(cols) if unit(c) in (0,12,14,15)};print('non-cut columns allowed',len(ok),flush=True)
with (O/'coarse.in').open('w') as f:
 for l in (A/'coarse.in').read_text().splitlines():
  v=list(map(int,l.split()));C=[j for j in v[2:] if j in ok];assert v[1]==len(v)-2;print(v[0],len(C),*C,file=f)
T=iter((A/'typeops').read_text().splitlines());nt=int(next(T));dif=[60-sum(a*b for a,b in zip(map(int,next(T).split()),(10,2,1))) for i in range(nt)];n=int(next(T));opts={}
for _ in range(n):
 a=list(map(int,next(T).split()));e,i,g=a[:3];bad=[dif[t] for t,k in zip(a[3::2],a[4::2]) if dif[t] for _ in range(k)];opts[e,i]=bad in ([12],[14],[15])
G={int(a[0]):int(a[2]) for l in (A/'six10.graphs').read_text().splitlines() if (a:=l.split())}
P=[]
for l in (A/'all-pair').read_text().splitlines():
 i,j=map(int,l.split())
 if opts[G[i],j]:P.append((i,j))
(O/'all-pair').write_text(''.join(f'{i} {j}\n' for i,j in P));print('eligible graph-profile keys',len(P),'in',len(set(i for i,j in P)),'graphs',flush=True)
pr=subprocess.run([B/'graph_hotdual','.',O/'typeops',O/'all-pair',O/'hot', '3','0','1'],cwd=O,text=True,capture_output=True,check=True);print(pr.stdout,flush=True)
out=subprocess.run([sys.executable,Path(__file__).with_name('k16_mixed_stage.py').resolve(),O,B,O/'verify',sys.argv[4] if len(sys.argv)>4 else '12000'],check=True);print('MIXED STAGE COMPLETED; inspect open records and WITNESS before conclusion',flush=True)
