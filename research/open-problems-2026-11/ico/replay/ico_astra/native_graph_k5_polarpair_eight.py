"""Try/verify pair-punctured all-one geometric residual, width eight. The only two rows that can jointly lose their rank-four part are the two axial pentagons. A timed-out solver produces no claim."""
from pathlib import Path
import json,sys,os,subprocess,gzip,tempfile,shutil,hashlib
from refined_cnf import best_fooling,encode
p=Path(__file__).resolve().parent;t=p/'nativeGraph';P=json.load((t/'K5rank4_poly.json').open());i0,i1=[P['Xrows'].index(i)for i in(13,15)];M=[[tuple(x)for x in r]for i,r in enumerate(P['matrix'])if i not in(i0,i1)];Q=t/'K5rank4PolarPair8.json';D=t/'K5rank4PolarPair8.drat.gz';lib=p.parent/'ico_mining/external/Cadical/build/cadical';mode=sys.argv[1]if len(sys.argv)>1 else'search'
if mode in ('cold','coldverify'):
 M=[r[::-1]for r in M[::-1]];Q=t/'K5rank4PolarPair8_reversed.json';D=t/'K5rank4PolarPair8_reversed.drat.gz';mode={'cold':'search','coldverify':'verify'}[mode]
with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as temp:
 d=Path(temp);f=d/'x';g=d/'p';h=d/'trim'
 if mode=='verify':b=json.load(Q.open());F=b['F'];assert b['h']==hashlib.sha256(D.read_bytes()).hexdigest()
 else:F=best_fooling(M,1.)
 print('punctured',len(M),len(M[0]),'fool',len(F),F,flush=True);encode(M,8,f,F,True,True,False)
 if mode=='verify':
  with gzip.open(D,'rb')as a,g.open('wb')as z:shutil.copyfileobj(a,z)
 else:
  q=subprocess.run([lib,'-q','-t','150','--no-binary',f,g],capture_output=True,text=True);print('solver',q.returncode,q.stdout[-100:],flush=True)
  if q.returncode!=20:sys.exit(0)
 if mode=='verify':assert b['c']==hashlib.sha256(f.read_bytes()).hexdigest()
 ck=subprocess.run(['/tmp/ico_drattrim',f,g,'-l',h],capture_output=True,text=True,check=True);assert 's VERIFIED'in ck.stdout
 if mode!='verify':
  with h.open('rb')as a,gzip.open(D,'wb')as z:shutil.copyfileobj(a,z)
  Q.write_text(json.dumps({'F':F,'c':hashlib.sha256(f.read_bytes()).hexdigest(),'h':hashlib.sha256(D.read_bytes()).hexdigest()},separators=(',',':')))
 print('PASS rank+>=9 for all-one remainder after both polar faces removed.',flush=True)
