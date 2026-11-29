"""Auxiliary T is only contained in a true Q section: may use *only* Q-extendible original facet rows. Fixed source geometry has 0 / 1 movable original-facet interval. Drop even that one entire row. Width11 of either true nested model implies width11 of all remaining exact 32/31 rows by same eleven common labels."""
from original19_contact_models import num
from original17_xc12_witness import h,SS,O,add,div,mul
import original18_four_split_core as vv
import polar_b17_last_joint as hp
from pathlib import Path
import subprocess,inspect,json,sys
def data(i):
 q=json.loads((h/'original18_six_witnesses'/f'{i:04d}.json').read_text());H=num(q['H']);V=num(q['V']);T=num(q['intervals']);rows=[x for x,v in enumerate(T)if v[0]==v[1]];assert len(rows)==32-i
 for k in rows:
  for j in range(30):
   a=O
   for s,c in zip(H[k],V):a=add(a,mul(s,c[j]))
   assert a==SS[k][j]
 print('physically forced 32 original height extent, source model',i,'fixed rows',len(rows),'movable deleted',[x for x in range(32)if x not in rows],flush=True);return [H[k]for k in rows]
def go(i):
 B=data(i);s=inspect.getsource(hp.run);a=s.index("else:code=subprocess.run([ca,");b=s.index("  print('solver/archived",a);s=s[:a]+"""else:
   import resource
   def capfile():resource.setrlimit(resource.RLIMIT_FSIZE,(47*1024**2,47*1024**2))
   code=subprocess.run([ca,'-q','-t',str(cap),cs,pf],capture_output=True,preexec_fn=capfile).returncode
"""+s[b:];n={};exec(s,dict(hp.__dict__,get=lambda n:B),n);n['run'](1,600,'--replay'in sys.argv,0,0,'original18_six_nested_'+str(i))
if __name__=='__main__':go(int(sys.argv[1]))
