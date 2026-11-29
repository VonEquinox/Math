from polar_ranktwo_bare_sat import gen,S,O
from polar_rankone_four_line import prlist,reps
from itertools import combinations
from pathlib import Path
import json,sys,subprocess,tempfile,gzip
h=Path(__file__).resolve().parent
def main(sh,m,s=4,limit=15,replay=False):
 nproof=0;ntotal=0
 import time
 for D,sz in reps(3):
  tag='_'.join(map(str,D));file=h/f'polar_ranktwo3_s{s}_{tag}.json'
  while not file.exists():time.sleep(1)
  X=json.loads(file.read_text());ee=list(map(tuple,X['E']));q=11-s;Z=X['union'][str(s)]
  with tempfile.TemporaryDirectory(prefix='ico2rk3')as t:
   t=Path(t)
   for k,aa in enumerate(Z):
    if k%m!=sh:continue
    a=int(aa);key=f'{tag}_s{s}_{k}';tar=h/'polar_ranktwo3_drat'/(key+'.gz');m0=h/'polar_ranktwo3_binary'/(key+'.txt')
    ntotal+=1
    if not replay and(tar.exists()or m0.exists()):continue
    E=[e for i,e in enumerate(ee)if not(a>>i&1)];dd=[[k for k,(a,b)in enumerate(E[:i])if S[a][j]==O or S[g][b]==O]for i,(g,j)in enumerate(E)];data=str(len(E))+'\n'+'\n'.join(' '.join(map(str,[i,len(v),*v]))for i,v in enumerate(dd));rr=subprocess.run(['/tmp/ico_gfool2',str(q+1),'9000000'],input=data,text=True,check=True,capture_output=True).stdout.split();an=[E[int(k)]for k in rr[3:]]
    if len(an)>q:print('SIMPLE',key,'of',len(Z),an,flush=True);continue
    cn=t/'in.cnf';p=t/'p';gen(key,cn,E,an,q)
    if replay:
     assert tar.exists();p.write_bytes(gzip.decompress(tar.read_bytes()));res=subprocess.run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True);assert 's VERIFIED' in res.stdout;nproof+=1;print('INDEPENDENT REPLAY PASS',key,flush=True);continue
    v=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t',str(limit),cn,p],capture_output=True)
    if v.returncode==10:
     m0.parent.mkdir(exist_ok=True);m0.write_bytes(v.stdout);print('ADMISSIBLE',key,'of',len(Z),'E',len(E),'clique',len(an),flush=True);continue
    if v.returncode!=20:print('OPEN',key,'of',len(Z),'E',len(E),flush=True);continue
    res=subprocess.run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True);assert 's VERIFIED'in res.stdout;tar.parent.mkdir(exist_ok=True);tar.write_bytes(gzip.compress(p.read_bytes(),5));print('PROVED',key,'of',len(Z),'E',len(E),'clique',len(an),'DRAT_size',tar.stat().st_size,flush=True)
 if replay:print('FINAL replay',sh,nproof,ntotal,flush=True);assert nproof==ntotal
if __name__=='__main__':main(*map(int,sys.argv[1:5]),replay='--replay'in sys.argv)
