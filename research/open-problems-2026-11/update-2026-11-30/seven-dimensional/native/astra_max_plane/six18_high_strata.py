"""Individually rerun archived six-cut spectra; completed exact zero is a negative, cap is unresolved. Spectra use true maximal six-cube catalog only; the wedge-only tail is separate."""
import sys,json,tempfile,subprocess
from pathlib import Path
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def work(lo,hi,sec,out):
 src=(S/'e6-typed.in').read_text().splitlines();out=Path(out);out.mkdir(exist_ok=True,parents=True)
 with tempfile.TemporaryDirectory(dir='/tmp')as tmp:
  w=Path(tmp);(w/'nonedge.bin').symlink_to(S/'nonedge.bin')
  for i in range(lo,min(hi,len(src))):
   loc=out/f'{i:04d}.json'
   if loc.exists():continue
   (w/'x').write_text(src[i]+'\n');raw=w/'w'
   try:
    p=subprocess.run([S/'edge5_excess',w/'x',raw,'6'],cwd=w,capture_output=True,text=True,timeout=sec,check=True);a=raw.read_text();lines=p.stdout.splitlines();assert lines[0].startswith('0 explicit excess/residual spectra')and lines[-1].startswith('TOTAL 1 strata with exact nonnegative excess');st='NO'if not a.strip()else 'spectrum'
   except subprocess.TimeoutExpired:
    st='open';a=''
   loc.write_text(json.dumps((st,a))); 
   if i%100==0 or st=='spectrum':print(i,st,flush=True)
if __name__=='__main__':work(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4])
