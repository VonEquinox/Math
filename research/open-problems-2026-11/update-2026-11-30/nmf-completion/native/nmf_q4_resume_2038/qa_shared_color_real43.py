from pathlib import Path
import os,re,subprocess as sp
w=Path(__file__).resolve().parent;d=Path('/tmp/euler_nmf_work');z=w/'rank8_m43_frontier_qa';Z=w/'rank8_m43_shared_color_qa';Z.mkdir(exist_ok=True);stats=[0]*5
for f in sorted(z.glob('*.words')):
 if 'frontier'in f.name:continue
 phys,j=f.stem.split('_');p,q=map(int,phys.split('x'));j=int(j)
 T={'11x9':14700,'9x11':14700,'9x9':4851,'10x9':13426,'10x10':9453}[phys]
 raw=sp.run([str(d/'r8_43gen_shared_color'),*map(str,[p,q,7,43,j,T])],env=dict(os.environ,ROW_ORDER='3'),capture_output=True,check=True)
 new=raw.stdout.splitlines();old=f.read_bytes().splitlines();assert set(new)<=set(old) and len(new)==len(set(new)) and len(old)==len(set(old));
 lg=raw.stderr.decode().strip();n=int(re.search(r'visits (\d+)',lg).group(1));orig=int(re.search(r'visits (\d+)',f.with_suffix('.log').read_text()).group(1));assert n<=orig;pr=int(re.search(r'SHAREDCOLOR-pruned (\d+)',lg).group(1));(Z/f.name).write_bytes(raw.stdout);(Z/f.with_suffix('.log').name).write_bytes(raw.stderr);
 for i,a in enumerate((1,orig,n,pr,len(old)-len(new))):stats[i]+=a
print('PASS actual uncapped subset outputs; cases,orig nodes,new nodes,contradictory prefixes,old canonical removed:',*stats)
