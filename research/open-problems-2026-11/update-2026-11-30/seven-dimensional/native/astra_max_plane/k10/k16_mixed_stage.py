#!/usr/bin/env python3
"""Postprocess completed graph_hotdual rows, using the already-proved single nonunit rule
to narrow 16-cut types, then apply exact independent aggregate split moments + integer DFS.
Usage: python k16_mixed_stage.py /path/to/aug16 /path/to/bin output-directory nodes"""
from pathlib import Path
import os,subprocess,sys,collections,json
A,B,O=map(lambda s:Path(s).resolve(),sys.argv[1:4]);O.mkdir(parents=True,exist_ok=True);nodes=int(sys.argv[4])
def run(args,name): 
 p=subprocess.run(list(map(str,args)),cwd=O,text=True,capture_output=True,check=True);(O/(name+'.log')).write_text(p.stdout+'\n'+p.stderr);return p.stdout
for fn in ('nonedge.bin','six10.graphs','six10.parts','six10.cols'):
 if not (O/fn).exists():(O/fn).symlink_to(A/fn)
gdone={int(l.split()[0]) for l in (A/'hot.log').read_text().splitlines()}
T=iter((A/'typeops').read_text().splitlines());n=int(next(T));C=[60-sum(a*b for a,b in zip(map(int,next(T).split()),(10,2,1))) for i in range(n)]
GL={int(s[0]):int(s[2]) for l in (A/'six10.graphs').read_text().splitlines() if (s:=l.split())}
stats=collections.Counter();o=open(O/'raw.in','w')
for l in (A/'hot.in').read_text().splitlines():
 row=list(map(int,l.split()));i,j,r=row[:3]
 if i not in gdone or GL[i]!=16:continue
 typ=row[3:3+3*r:3];cnt=row[4:3+3*r:3];bad=[C[t] for t,m in zip(typ,cnt) if C[t] for _ in range(m)]
 if len(bad)!=1 or bad[0] not in (12,14,15):continue
 print(l,file=o);stats[i]+=1
o.close();print('complete graph-hotdual rows',sorted(gdone),'mixed-survivors',dict(stats),flush=True)
print(run([B/'sig_moments','six10','raw.in','mom.in',1],'moment').strip(),flush=True)
print(run([B/'sig_mcut_cross','six10','mom.in','mom.rows',48],'rows').strip(),flush=True)
s=run([B/'sig_search_cut',10,25,'six10','mom.in',nodes,'mom.rows'],'dfs')
print(s.splitlines()[-1],flush=True);unknown=[l for l in s.splitlines() if ' closed 0 ' in l];print('open records:',len(unknown),flush=True);(O/'open.log').write_text('\n'.join(unknown)+'\n')
