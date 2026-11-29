"""Physical per-cap check. Write small DRAT per successfully verified class only. Never translate a timeout, or the incremental discovery solver alone, into an excluded class. For low-volume early reporting allow --all only after checking bar and adequate free storage."""
from pathlib import Path
import tempfile,os,subprocess,sys,gzip,json,shutil,threading,time,hashlib
p=Path(__file__).resolve().parent;t=p/'nativeGraph';T=t/'cases';T.mkdir(exist_ok=True);D=p.parent/'ico_mining/external/Cadical/build/cadical';C=Path('/tmp/ico9sixpure/K5case');A=t/'K5pairAtlas.dat';args=list(map(int,sys.argv[1:]));sec=args.pop(0);existing={int(f.name.split('.')[0])for f in T.glob('*.pass')};known={int(a[0])for l in(t/'K5guardScoutA.log').open()if(a:=l.split())and a[2]=='20'};model=json.load((t/'K5capOrbits.json').open());sizes=dict((i,len(g))for i,g in model['orbits']);U=args or sorted(known-existing,key=lambda i:-i.bit_count())[:16];print('planned',len(U),'scope explicit needed',flush=True)
for i in U:
 if i in existing:continue
 # Refuse to add big new blobs if local free storage low; leave data and all prior proofs untouched.
 if shutil.disk_usage(t).free<600*1024**2 or shutil.disk_usage('/tmp').free<430*1024**2:print('local proof budget check',i,flush=True);break
 with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as x:
  f=Path(x)/'f';raw=Path(x)/'pr';rc=subprocess.run([C,A,str(i),f],capture_output=True,text=True,check=True);s=subprocess.run([D,'-q','--no-binary','-t',str(sec),f,raw],capture_output=True,text=True);print('physical class',i,s.returncode,'source orbit size',sizes[i],'uncompressed generated proof bytes',raw.stat().st_size if raw.exists()else 0,flush=True)
  if s.returncode!=20:continue
  trim=Path(x)/'coreproof';a=subprocess.run(['/tmp/ico_drattrim',f,raw,'-l',trim],capture_output=True,text=True,check=True);assert 's VERIFIED'in a.stdout;d2=subprocess.run(['/tmp/ico_drattrim',f,trim],capture_output=True,text=True,check=True);assert 's VERIFIED'in d2.stdout;raw=trim;out=T/f'{i}.drat.gz'
  if raw.stat().st_size>180*1024**2:print('valid but not archived: size ceiling',i,flush=True);continue
  with raw.open('rb')as s,gzip.open(out,'wb',compresslevel=4)as d:shutil.copyfileobj(s,d,262144)
  if out.stat().st_size>20*1024**2:print('uniquely owned oversized proof, monitor storage',i,flush=True)
  (T/f'{i}.pass').write_text(json.dumps({'i':i,'h':hashlib.sha256(f.read_bytes()).hexdigest(),'proof':hashlib.sha256(out.read_bytes()).hexdigest(),'size':sizes[i],'result':rc.stdout,'drat':a.stdout[-514:]},separators=(',',':')));print('DRAT FULL PASS',i,sizes[i],out.stat().st_size,flush=True)
