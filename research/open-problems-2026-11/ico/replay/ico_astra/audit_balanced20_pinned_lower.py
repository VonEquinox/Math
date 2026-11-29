"""12-fooling set, fractional rectangle cut or budgeted width-11 SAT on the truly forced nested slack, not on all unforced canonical vertices. Disk-bounded proof replay."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import json,subprocess,sys,os
h=Path(__file__).resolve().parent
def test():
 M=[[tuple(map(F,x))for x in r]for r in json.loads((h/'balanced20_pinned_nested.json').read_text())['S']];O=(0,0);t=[(i,j)for i,r in enumerate(M)for j,x in enumerate(r)if x!=O];ed=[[k for k,(a,b)in enumerate(t[:n])if M[i][b]==O or M[a][j]==O]for n,(i,j)in enumerate(t)];s=str(len(ed))+'\n'+'\n'.join(' '.join(map(str,[i,len(a),*a]))for i,a in enumerate(ed));v=subprocess.run(['/tmp/ico_gfool2','12','30000000'],input=s,text=True,capture_output=True,check=True).stdout.split();ss=[t[int(i)]for i in v[3:]];assert all(M[i][b]==O or M[a][j]==O for (i,j),(a,b)in combinations(ss,2));print('42x20 actual nested slack nonzeros',len(t),'literal fooling lower',len(ss),ss,flush=True)
 if len(ss)>=12:return
 if '--sat'in sys.argv or '--replay'in sys.argv:
  import polar_b17_last_joint as hp,inspect;from tempfile import TemporaryDirectory
  # Present disk ceiling restricted by all workers. Proofs may grow, so stream as binary to gzip and only uncompress bounded-size archived runs.
  r=inspect.getsource(hp.run);a=r.index("else:code=subprocess.run([ca,");b=r.index("  print('solver/archived",a);r=r[:a]+"""else:
   import resource
   def capfile():resource.setrlimit(resource.RLIMIT_FSIZE,(52*1024**2,52*1024**2))
   code=subprocess.run([ca,'-q','-t',str(cap),cs,pf],capture_output=True,preexec_fn=capfile).returncode
"""+r[b:];ns={};exec(r,dict(hp.__dict__,get=lambda _:M),ns);ns['run'](1,300,'--replay'in sys.argv,0,0,'balanced20_pinned_nested_lower')
test()
