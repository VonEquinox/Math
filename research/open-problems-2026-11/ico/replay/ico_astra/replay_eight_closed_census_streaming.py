"""Full fresh regeneration from the six/seven source seeds without storing a second 87MB/26MB raw census. First compare output streams byte-for-byte via SHA256 (also matching byte count), then regenerate the next stage from the thereby checked archived file."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,subprocess,tempfile,os
h=Path(__file__).resolve().parent
def dig(p):
 r=hashlib.sha256();n=0
 with Path(p).open('rb',buffering=1024*1024)as f:
  while b:=f.read(1<<20):r.update(b);n+=len(b)
 return n,r.hexdigest()
def main():
 with tempfile.TemporaryDirectory()as td:
  t=Path(td)
  def run(name,args,outs):
   e=t/name;subprocess.run(['g++','-O3','-std=c++17',h/(name+'.cpp'),'-o',e],check=True);fif={a:t/(a+'.fifo')for a in outs}
   for f in fif.values():os.mkfifo(f)
   with ThreadPoolExecutor(max_workers=len(outs))as pool:
    jobs={j:pool.submit(dig,p)for j,p in fif.items()}
    with (t/'stage.log').open('w')as log:subprocess.run([e,*[str(fif[a])if a in fif else str(h/a)if(h/a).exists()else str(a)for a in args]],stdout=log,check=True)
    for j,f in jobs.items():
     z=f.result();assert z==dig(h/j);print('bit exact regenerated',j,*z,flush=True)
    print((t/'stage.log').read_text().splitlines()[-1],flush=True)
  run('eight_direction_extensions',['six_projective_representatives.dat','seven_projective_sign_types.dat','eight_projective_sign_superset.dat','2'],['eight_projective_sign_superset.dat'])
  run('eight_chart_isomorphism',['eight_projective_sign_superset.dat','eight_sign_three.dat'],['eight_sign_three.dat'])
  run('eight_direction_multiplicity',['eight_sign_three.dat','eight_raw_30.dat','30','10'],['eight_raw_30.dat'])
  run('eight_direction_reduce',['eight_sign_three.dat','eight_raw_30.dat','eight_reduced_30.dat','eight_provenance_30.dat'],['eight_reduced_30.dat','eight_provenance_30.dat'])
  print('PASS complete fresh 151197-class eight-direction enumeration from geometric signed seeds; five archived streams identical; no large duplicate files left.',flush=True)
if __name__=='__main__':main()
