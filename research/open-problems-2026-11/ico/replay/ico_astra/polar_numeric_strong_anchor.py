from polar_ranktwo_bare_sat import gen,S,O
from pathlib import Path
from itertools import combinations
import sys,json,subprocess,tempfile,gzip
h=Path(__file__).resolve().parent

def main(k,n,ix):
 x=json.loads((h/f'polar_ranktwo2_numeric_0_{k}.json').read_text());p=next(t for t in x['profiles']if t['ip']==n);full=list(map(tuple,x['E']));orig=int(p['for_old'][ix][0]);e=[v for i,v in enumerate(full)if not(orig>>i&1)];edges=[[u for u,(a,b)in enumerate(e[:t])if S[i][b]==O or S[a][j]==O]for t,(i,j)in enumerate(e)];inp=str(len(e))+'\n'+'\n'.join(' '.join(map(str,[i,len(s),*s]))for i,s in enumerate(edges));o=subprocess.run(['/tmp/ico_gfool2','9','30000000'],input=inp,text=True,capture_output=True,check=True).stdout.split();anc=[e[int(t)]for t in o[3:]];print('physical',k,n,ix,'true-mandatory',len(e),'deep anchor',o[:3],anc,flush=True)
 if len(anc)>8:return
 with tempfile.TemporaryDirectory(prefix='ico_r2strong')as td:
  t=Path(td);cn=t/'input';pf=t/'drat';gen('numeric-strong',cn,e,anc,8);sol=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t','220',cn,pf],capture_output=True);print('bare result code',sol.returncode,flush=True)
  if sol.returncode==20:
   txt=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in txt;(h/f'polar_num_strong_{k}_{n}_{ix}.gz').write_bytes(gzip.compress(pf.read_bytes(),5));print('PASS alternate strong anchor golden joint capacities plus independently verified eight-label contradiction',flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
