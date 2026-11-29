from polar_ranktwo_bare_sat import gen,S,O
from polar_rankone_four_line import prlist,reps
from itertools import combinations
from pathlib import Path
from functools import reduce
import json,sys,subprocess,tempfile,gzip
h=Path(__file__).resolve().parent
def main(sh,m,replay=False):
 seen=0;orbs=0;geo=0;cached=0
 import os
 for o,(D,size)in enumerate(reps(4)):
  if o%m!=sh:continue
  orbs+=size;tag='_'.join(map(str,D));X=json.loads((h/('polar_four_tree_'+tag+'.json')).read_text())['profiles'];P=prlist(D)
  ee=[(i,j)for i in range(30)for j in range(32)if j not in D and S[i][j]!=O];full=(1<<len(ee))-1
  def mask(r,c):return sum(1<<k for k,(i,j)in enumerate(ee)if r>>i&c>>j&1)
  for s in [5,4]:
   q=11-s;A=set()
   for pp in X:
    pr=P[pp['p']]
    if len(pr)!=s or max(sum(t>>j&1 for t in pr)for j in D)>2:continue
    for _,Y in pp.get('face_tuples',[]):a=reduce(int.__or__,(mask(r,c)for r,c in Y),0);A.add(a)
   worst=[]
   for a in sorted(A,key=lambda a:(a.bit_count(),a),reverse=True):
    if all(a&~b for b in worst):worst.append(a)
   if not worst:continue
   geo+=len(worst)
   with tempfile.TemporaryDirectory(prefix='ico_r2d4')as t:
    t=Path(t)
    for k,a in enumerate(worst):
     E=[v for i,v in enumerate(ee)if not(a>>i&1)];key=f'{tag}_s{s}_{k}';tar=h/'polar_ranktwo4_drat'/(key+'.gz')
     if not replay and tar.exists():print('CACHED proof',key,'of',len(worst),flush=True);continue
     if s==4 and D==(0,2,4,6):E=list(map(tuple,json.loads((h/'polar_coplanar_last_value.json').read_text())['E']))
     ed=[[k for k,(a,b)in enumerate(E[:i])if S[a][j]==O or S[g][b]==O]for i,(g,j)in enumerate(E)];data=str(len(E))+'\n'+'\n'.join(' '.join(map(str,[i,len(v),*v]))for i,v in enumerate(ed));rr=subprocess.run(['/tmp/ico_gfool2',str(q+1),'800000'],input=data,text=True,check=True,capture_output=True).stdout.split();an=[E[int(k)]for k in rr[3:]]
     if len(an)>q:print('FOUND SIMPLE',key,'of',len(worst),'cells',an,flush=True);continue
     cn=t/'in.cnf';p=t/'p';gen(key,cn,E,an,q)
     if replay:
      assert tar.exists();p.write_bytes(gzip.decompress(tar.read_bytes()));res=subprocess.run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True);assert 's VERIFIED' in res.stdout;seen+=1;print('INDEPENDENT REPLAY PASS',key,'of',len(worst),flush=True);continue
     v=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--no-binary','-t','15',cn,p],capture_output=True)
     if v.returncode!=20:print('SURVIVES'if v.returncode==10 else 'UNKNOWN',key,'of',len(worst),'E',len(E),'clique',len(an),flush=True);continue
     res=subprocess.run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True);assert 's VERIFIED' in res.stdout;tar.parent.mkdir(exist_ok=True);tar.write_bytes(gzip.compress(p.read_bytes(),5));print('PROVED',key,'of',len(worst),'E',len(E),'clique',len(an),'proof_size',tar.stat().st_size,flush=True)
 if replay:print('FINAL REPLAY',sh,m,'physical',orbs,'maximal geometries',geo,'all certificates',seen,flush=True);assert seen==geo
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),'--replay'in sys.argv)
