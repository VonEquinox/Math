"""Only for attempting a constructive witness before the full enumeration is finished; no negative statement about the main branch can follow."""
from pathlib import Path
from collections import defaultdict
import sys,subprocess
p=Path(__file__).resolve().parent;name=sys.argv[1];n=int(sys.argv[2]);base=p/'h2fast'/name;u=name+'-partial'+str(n);tar=p/'h2fast'/u
for e in('-normal.in','-specials.txt'):
 path=p/'h2zero'/(u+e)
 if not path.exists():path.symlink_to(name+e)
x=Path(str(base)+'-projected-fibres.in').read_text().splitlines();y=Path(str(base)+'-projected-orient.in').read_text().splitlines();z={int(t.split(' ',1)[0])for t in y[:-1]};ids={int(q.split(' ',1)[0])for q in x[:-1]if int(q.split(' ',1)[0])in z};ids=set(sorted(ids)[:n]);assert ids
Path(str(tar)+'-projected-fibres.in').write_text('\n'.join(q for q in x if int(q.split(' ',1)[0])in ids)+'\n');Path(str(tar)+'-projected-orient.in').write_text('\n'.join(q for q in y[:-1]if int(q.split(' ',1)[0])in ids)+'\n')
subprocess.run([sys.executable,'-B',str(p/'finish_projected_lower.py'),'h2fast','h2zero',u,str(base)+'-pcsig.gz'],check=True)
