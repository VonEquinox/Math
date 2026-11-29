"""Accompanying Cadical proof and independently replayed DRAT for exact 18x30 forced coefficient matrix. Gzip the solver stream immediately, leaving no full text trial files in user's workspace."""
from pathlib import Path
import os,sys,subprocess,tempfile,gzip,threading,shutil,hashlib
p=Path(__file__).resolve().parent;t=p/'nativeGraph';exe=p.parent/'ico_mining/external/Cadical/build/cadical';cn=Path(sys.argv[1]);nm=sys.argv[2]if len(sys.argv)>2 else'K4';cert=t/(nm+'.drat.gz')
if not cert.exists():
 with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as d:
  fifo=Path(d)/'proof';os.mkfifo(fifo)
  def save():
   with fifo.open('rb')as x,gzip.open(cert,'wb',compresslevel=3)as y:shutil.copyfileobj(x,y,1<<18)
  z=threading.Thread(target=save);z.start();w=subprocess.run([exe,'-q','--no-binary','-t','270',cn,fifo],capture_output=True,text=True);z.join();print('solver',w.returncode,w.stdout[-200:],cert.stat().st_size,flush=True);assert w.returncode==20
with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as d:
 proof=Path(d)/'proof'
 with proof.open('wb')as y,gzip.open(cert,'rb')as x:shutil.copyfileobj(x,y,1<<18)
 print('verification begins',proof.stat().st_size,'text bytes',flush=True);w=subprocess.run(['/tmp/ico_drattrim',cn,proof],capture_output=True,text=True);print(w.stdout[-770:],flush=True);assert w.returncode==0 and 's VERIFIED'in w.stdout
print('PASS',nm,'CNF sha256',hashlib.sha256(cn.read_bytes()).hexdigest(),'DRAT',hashlib.sha256(cert.read_bytes()).hexdigest(),flush=True)
