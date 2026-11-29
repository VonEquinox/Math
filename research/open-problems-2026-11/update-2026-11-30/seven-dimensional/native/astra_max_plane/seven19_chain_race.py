"""Second-pass complete native count after order selecting on a capped pilot. A candidate is NO only if an entire uncapped-by-completion tree finishes."""
import sys,os,subprocess,json,tempfile
from pathlib import Path
import numpy as np
from seven19_chain_io import pkg
f,front,log=sys.argv[1:4];tries=int(sys.argv[4])if len(sys.argv)>4 else 7;cap=int(sys.argv[5])if len(sys.argv)>5 else 500000000;out=Path(log);rng=np.random.default_rng(741923+int(Path(f).parent.name[4:]))
with tempfile.TemporaryDirectory(dir='/tmp')as td:
 z=Path(td)/'raw'
 if not pkg(f,front if Path(front).exists()else None,z):out.write_text('DUAL_NO\n');print('DUAL_NO');sys.exit()
 txt=z.read_text().splitlines(keepends=True);base=list(map(int,txt[1].split()));orders=[base,base[::-1],base[::2]+base[1::2],base[1::2]+base[::2]]
 for k in range(tries):orders.append(rng.permutation(8).tolist())
 def run(o,ms):
  txt[1]=' '.join(map(str,o))+'\n';z.write_text(''.join(txt));st=subprocess.run([os.environ.get('SEVEN_CHAIN_EXE','/tmp/s19chainfast'),str(z),'100000000',str(ms)],capture_output=True,text=True,check=True).stdout;return st
 for o in orders[:tries]:
  st=run(o,min(2500000,cap));w=st.split()
  if 'OPEN'not in w:out.write_text('order '+' '.join(map(str,o))+'\n'+st);print(st.strip(),o,flush=True);sys.exit()
  # Lower work per fixed depth here is a heuristic; it never reports an unclosed tree as infeasible.
 for o in orders[:3]:
  st=run(o,cap)
  if 'OPEN'not in st.split():out.write_text('order '+' '.join(map(str,o))+'\n'+st);print(st.strip(),o,flush=True);sys.exit()
 out.write_text('OPEN\n')
