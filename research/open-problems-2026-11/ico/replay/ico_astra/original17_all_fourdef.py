"""Extend exact 13-unit/true intersecting endpoint sieve to every four-defect physical orbit. Uses each orbit's actual quotient dimension (four or five). Never treats a candidate pencil, plane or open interval as excluded without complete algebraic testing."""
from pathlib import Path
import inspect,sys,json,subprocess
import original_four_double_endpoints as om
import original17_restrict_highfaces as rf
import original17_highface_matching as mm
import original17_highface_finish as ff
from native_four_defect_orbits import get
h=Path(__file__).resolve().parent
def reb(f,sw,ctx):
 s=inspect.getsource(f)
 for a,b in sw:
  assert a in s,a;s=s.replace(a,b)
 out={};exec(s,dict(f.__globals__,**ctx),out);return out[f.__name__]
def go(d):
 D=tuple(d);home=h/('original17_fourdef_'+'_'.join(map(str,d)));home.mkdir(exist_ok=True)
 setup=reb(om.setup,[('assert len(J)==9 and J[:4]==list(range(4))and J[-2]>=11','assert len(J)in (8,9)and J[:4]==list(range(4))and J[-1]>=11'),('len(ref(A1)[0])==2','len(ref(A1)[0])==len(J)-7'),('for t in range(5)','for t in range(len(J)-4)'),('f\'original_double_{k}_native.dat\'','"native.dat"'),('f\'original_double_{k}_basis.json\'','"basis.json"')],{'h':home})
 make=reb(rf.make,[('D=(0,1,2,3);X,I=setup(D)','D=D0;X,I=setup(D)'),('ids==list(range(9))','ids==list(range(len(X[0])))'),('(5-len(hs)','(len(X[0])-4-len(hs)'),('5-len(t)for t in Z','len(X[0])-4-len(t)for t in Z')],{'h':home,'D0':D,'setup':setup})
 make();dim=len((home/'native.dat').read_text().splitlines()[1].split())//2
 match=reb(mm.go,[('len(H)>4','len(H)>=dim'),('len(H1)<5','len(H1)<dim'),('if rank==5:','if rank==dim:'),('5-len(v)for v in Q','dim-len(v)for v in Q')],{'h':home,'dim':dim});match()
 source=inspect.getsource(ff.go);source=source.replace('original_double_0_1_2_3_native.dat','native.dat').replace('assert len(B)==2;F=set()',"\n  if len(B)>2:other+=1;continue\n  F=set()").replace('W1=set();occ','W1=set();other=0;opened=0;occ').replace("assert w<0 or w>17,(i,t,w,'WHOLE OPEN INTERVAL')","\n   if 0<w<=17:opened+=1;W1.add(v)").split(' assert len(W1)==1;')[0]+""" print('COMPLETE general real highface screen',D0,'higher-dimensional candidate flats not evaluated',other,'genuine open intervals at width<=17',opened,'literal boundaries or representative points',len(W1),'isolated bins',occ,'line boundaries',rays,'open',op,flush=True)
 (h/'final.json').write_text(json.dumps(dict(D=D0,unresolved_flats=other,feasible_intervals=opened,count=len(W1),points=[[[str(a),str(b)]for a,b in v]for v in sorted(W1)]),separators=(',',':'))+'\\n')
"""
 aux={};exec(source,dict(ff.go.__globals__,h=home,D0=D),aux);aux['go']()
if __name__=='__main__':go(tuple(map(int,sys.argv[1].split('_'))))
