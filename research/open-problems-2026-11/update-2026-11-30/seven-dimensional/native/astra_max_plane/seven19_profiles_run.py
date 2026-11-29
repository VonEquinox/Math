from seven19_warm_bounds import run
from pathlib import Path
import sys
inp,out,ms=sys.argv[1:4]
fs=sorted(Path(inp).glob('type*/*.npz'),key=lambda p:p.stat().st_size)
for f in fs:
 w=Path(out)/f.parent.name
 if (w/(f.stem+'.json')).exists():continue
 print('profile',f.parent.name,flush=True);run(f,float(ms),str(w))
