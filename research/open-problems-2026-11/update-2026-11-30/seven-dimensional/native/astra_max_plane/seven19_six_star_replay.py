"""Fresh complete replay for the 6-leaf star plus isolated label. Crossbind both canonical 6-source sets to the two native original coordinate certificates, and verify that K>6 is eliminated by both geometrically correct integer recursions."""
from pathlib import Path
from seven19_six_responder_replay import run
from seven19_six_bundles import compile0
from seven19_seed_price_replay import replay
import os,sys,subprocess,json,struct
P=Path(__file__).resolve().parent;G=220336128
def main(dst):
 p=Path(dst).resolve();p.mkdir(exist_ok=True,parents=True);assert not(p/'generic-q7').exists();al=p/'case';al.write_text(f'{G} 6\n');compile0(p)
 for k in range(6,13):
  if k>6:os.environ['EULER_QSUB']=str(p/'bounds')
  run(p,al,k,str(G));d=p/f'{G}-{k}';left=13-k;q=p/'bounds';q.mkdir(exist_ok=True);os.link(d/'qsub',q/f'q{left}');a=(d/'count').read_text();b=subprocess.check_output([p/'bundle',d,'--csp'],text=True);print(b,flush=True)
  if k>6:assert a.rstrip().endswith('sections 0')and b.rstrip().endswith('actual three-cubes 0');continue
  assert a.rstrip().endswith('sections 2') and b.rstrip().endswith('actual three-cubes 2');ln=(d/'input').read_text().splitlines();N=int(ln[0].split()[2]);H=[int(l.split()[0])+(int(l.split()[1])<<64)for l in ln[2:2+N]];ks=list(struct.iter_unpack('<6i',(d/'x.key').read_bytes()));assert len(ks)==2
  for j,ii in enumerate(ks):
   cert=P/'certificate_examples'/f'seven19_6star_terminal_{j}.small.json';data=json.loads(cert.read_text());assert int(data['g'])==G and sorted(int(h)for h in data['H'])==sorted(H[i]for i in ii);replay(cert,p/f'terminal{j}')
 print('PASS complete native original 6-star')
if __name__=='__main__':main(sys.argv[1])
