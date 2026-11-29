"""Automatically generate and verify row/column deletion certificates for the half table."""
from refined_cnf import *
from reflection_search import G
import subprocess as sb,os,gzip,shutil
B=393967375;C=72931325
AR=[i for i in range(32) if B>>i&1];AC=[j for j in range(30) if C>>j&1];gg=[g for g in G if {g[i] for i in AR}==set(AR) and {g[32+j] for j in AC}==set(AC)];assert len(gg)==4

def orbits(seq,p):
 rem=set(seq);out=[]
 while rem:
  a=min(rem);u=sorted({g[p+a] for g in gg});out.append((a,u));rem-=set(u)
 return out

def run(secs):
 h=Path(__file__).resolve().parent;data=h/'half_delete';data.mkdir(exist_ok=True);sol=h.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical'; full=load(False)
 T=[('r',a,u) for a,u in orbits(AR,0)]+[('c',a,u) for a,u in orbits(AC,32)];print('orbits',T,flush=True)
 for what,a,u in T:
  name=f'{what}{a}';rr=[i for i in AR if what=='c' or i!=a];cc=[j for j in AC if what=='r' or j!=a];S=[[full[i][j] for j in cc] for i in rr];cnf=f'/tmp/ico_del_{name}.cnf';pf=f'/tmp/ico_del_{name}.drat';anc=best_fooling(S,.4);encode(S,9,cnf,anc)
  with (data/f'{name}.log').open('w') as f:proc=sb.run([str(sol),'-t',str(secs),cnf,pf],stdout=f)
  meta=json.loads(Path(cnf+'.json').read_text());meta.update(type=what,deleted=a,orbit=u,status=proc.returncode)
  if proc.returncode==20:
   with (data/f'{name}.verify').open('w') as f:ver=sb.run(['/tmp/drat-trim',cnf,pf],stdout=f)
   text=(data/f'{name}.verify').read_text();assert 's VERIFIED' in text
   with open(pf,'rb') as fs,gzip.open(data/f'{name}.drat.gz','wb',compresslevel=5) as fd:shutil.copyfileobj(fs,fd)
   meta['verified']=True
  Path(pf).unlink(missing_ok=True);Path(cnf).unlink(missing_ok=True);Path(cnf+'.json').unlink(missing_ok=True);(data/f'{name}.json').write_text(json.dumps(meta)+'\n');print('RESULT',name,meta['status'],meta.get('verified'),flush=True)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 45)
