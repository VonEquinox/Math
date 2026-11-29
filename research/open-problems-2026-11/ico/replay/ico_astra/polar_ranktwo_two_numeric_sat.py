"""Verify exact multi-Γ0 atom lower residual via an independently checked outside bare cover necessity. This selectable scout's *UNSAT with verified proof*, not timeout, yields an exclusion."""
from polar_ranktwo_two_choices import gen,h
from pathlib import Path
import json,sys,subprocess,tempfile,gzip

def run(D,pi,first,step,limit):
 x=json.loads((h/('polar_ranktwo2_numeric_'+'_'.join(map(str,D))+'.json')).read_text());e=list(map(tuple,x['E']));p=next(t for t in x['profiles']if t['ip']==pi);q=11-p['s'];new=[int(t)for t in p['new']];oorig=next(u for u in json.loads((h/('polar_ranktwo2_scopes_'+'_'.join(map(str,D))+'.json')).read_text())['profiles']if u['ip']==pi);assert p['old']==oorig['groups'][0];folder=h/'polar_ranktwo2_numeric_drat';folder.mkdir(exist_ok=True)
 with tempfile.TemporaryDirectory(prefix='ico_r2twonum')as tt:
  tmp=Path(tt)
  for i in range(first,len(p['old']),step):
   for ii,a in enumerate(p['for_old'][i]):
    a=int(a);b=int(p['old'][i]);assert not(a&~b);out=tmp/'a.cnf';pf=tmp/'p';key='_'.join(map(str,[*D,pi,i,ii]));target=folder/(key+'.gz');ifexists=target.exists()
    if ifexists:continue
    n,fa,ct=gen(e,[[a]],q,out);v=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t',str(limit),out,pf],capture_output=True)
    if v.returncode!=20:print('OPEN'if v.returncode!=10 else'SUPPORT',key,'binary/numeric mandatory',len(e)-b.bit_count(),ct,'anchors',fa,flush=True);continue
    txt=subprocess.run(['/tmp/ico_drattrim',out,pf],capture_output=True,text=True);assert 's VERIFIED'in txt.stdout;target.write_bytes(gzip.compress(pf.read_bytes(),4));print('PROVED',key,'binary/numeric mandatory',len(e)-b.bit_count(),ct,'anchors',fa,'bytes',target.stat().st_size,flush=True)
if __name__=='__main__':run(tuple(map(int,sys.argv[1:3])),*map(int,sys.argv[3:]))
