from pathlib import Path
import sys,subprocess,json,os,tempfile
import numpy as np
from seven19_chain_io import pkg
src,fr,graphs,od=sys.argv[1:5];ms=int(sys.argv[5])if len(sys.argv)>5 else 90000000
fs=sorted(Path(src).glob('type*/*.npz'),key=lambda f:f.stat().st_size)if graphs=='all'else sorted(Path(src).glob('g*.npz'),key=lambda f:f.stat().st_size)
if os.environ.get('SEVEN_SHARD'):
 a,b=map(int,os.environ['SEVEN_SHARD'].split('/'));fs=fs[a::b]
out=Path(od);out.mkdir(exist_ok=True,parents=True)
for f in fs:
 key=(f.parent.name+'-' if graphs=='all'else'')+f.stem;ff=Path(fr)/(f.parent.name if graphs=='all'else'')/(f.stem+'.json');dest=out/(key+'.log')
 if dest.exists():continue
 if ff.exists()and json.loads(ff.read_text())['st']=='NO':
  print(key,'DUAL_NO',flush=True);dest.write_text('DUAL_NO\n');continue
 with tempfile.TemporaryDirectory(dir='/tmp')as tmp:
  z=Path(tmp)/'input';ready=pkg(f,ff if ff.exists()else None,z)
  if not ready:msg='DUAL_NO\n'
  else:
   v=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chain'),str(z),'5000000',str(ms)],capture_output=True,text=True,check=True);msg=v.stdout;print(key,msg.strip(),flush=True)
  dest.write_text(msg)
