"""Last two 839-d5 residual colours: independently regenerate the exact cross-basis filter, validate its two physical certificates, and compare with the primary raw-lift ledger."""
import subprocess,sys,hashlib,tempfile
from pathlib import Path
p=Path(__file__).resolve().parent;cat=Path(sys.argv[1])if len(sys.argv)>1 else Path('/tmp/euler-signed839d5.pool')
with tempfile.TemporaryDirectory()as d:
 o=Path(d);x=subprocess.check_output([sys.executable,'-B',p/'bridge_two_bases.py',cat,o],text=True);assert x==(p/'839-basis-bridge.log').read_text();print(x,end='')
 for h,N,log in [('744dc60eb8ac',121,'839d5-bridge-744dc60eb8ac.log'),('c0b18ff66a34',166,'839d5-bridge-cut-c0b18ff66a34.log')]:
  for k in ((p/'indexop-signed-controls.log')if N==121 else(p/'cutfirst-signed-controls.log'),):assert k.read_text().count('full128 independently multiplied')==3
  z=(p/log).read_text().strip().split();m={z[i]:int(z[i+1])for i in range(8,len(z),2)};assert z[:8]==['SIGNED_POTENTIAL','839-5','tier','-1','mode','1','verdict','NO']and m['allB']==m['tierB']==m['ternary']==N and m['actual-oriented']==0
  fr=(o/(h+'.pool')).read_text();assert len(fr.splitlines())==N+1 and ('RESIDUE-RESTRICTED '+h)in fr.splitlines()[-1];print('PASS complete disjoint signed pool',h,N,'physical restricted source',log,'sha256',hashlib.sha256(fr.encode()).hexdigest())
a=(p/'lanes-1504.log').read_text();assert '839-5 243 / 243 'in a and "'n': 860, 'done': 860"in a and '839-5 NO P 5 T 9' in a
b=(p/'signed-native-1457.log').read_text();assert '839-6 finished tiers [0, 1, 2, 3, 4] count 6147 / 6147'in b;print('PASS primary all243 ternary atoms incl860 marked lifts, plus independent signed-on-last-287; complementary seven-type d6 all6147 covered separately')
