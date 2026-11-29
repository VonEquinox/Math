"""Every genuine four-defect width18 / four direct vertex possibility: check all real terminal positive-contact slope points and pencils by explicit Q(phi) native endpoints, recording actual off-plane shore budgets and locations, incl continuum flags; handle the sole projective parameter plane by exact supporting-wall ray specialization."""
from original17_highface_finish import *
from polar_threelevel_pencils import add
from pathlib import Path
from tempfile import TemporaryDirectory
from three_source_one_triple_setup import en
import subprocess,json
def compile1(d,t):
 s=(h/'three_source_pencil_endpoints.cpp').read_text().replace('H[30][32][4]','H[30][32]['+str(d)+']').replace('V[2][4]','V[2]['+str(d)+']').replace('k<4','k<'+str(d)).replace('u<4','u<'+str(d))
 s=s.replace('void state(', 'int flat_id=0,OPEN=0;void state(').replace('total[{id[0],id[1]}]++;','total[{id[0],id[1]}]++;if(id[0]+id[1]<=14)cout<<"REAL "<<flat_id<<" "<<OPEN<<" "<<inf<<" "<<t.a<<" "<<t.b<<" "<<t.c<<" "<<id[0]<<" "<<id[1]<<endl;')
 s=s.replace('int d;cin>>d;', 'flat_id=c;OPEN=0;int d;cin>>d;').replace('if(E.empty())state(C,O,false,tot);else{state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);','if(E.empty()){OPEN=1;state(C,O,false,tot);OPEN=0;}else{OPEN=1;state(C,E.front()-I,false,tot);state(C,E.back()+I,false,tot);OPEN=0;').replace('state(C,m,false,tot);','OPEN=1;state(C,m,false,tot);OPEN=0;')
 f=t/f'p{d}.cpp';e=t/f'p{d}';f.write_text(s);subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',f,'-o',e],check=True);return e
def one(f,ex,pl):
 st=f.stem.split('_');D=tuple(map(int,st[:4]));m='_'.join(st[:4]);home=h/('original17_fourdef_'+m);F=home/'native.dat'if D!=(0,1,2,3)else h/'original_double_0_1_2_3_native.dat'
 it=iter(F.read_text().splitlines());assert int(next(it))==4;forms=[list(map(int,next(it).split()))for _ in range(4)];dim=len(forms[0])//2;N=int(next(it));assert N==26;labels=[j for j in range(30)if j not in D];C=[];ds=[str(N)]
 for j in labels:
  raw,n=map(int,next(it).split());rows=[];T={}
  for k in range(n):
   mask,*v=map(int,next(it).split());x=list(zip(v[::2],v[1::2]));rows.append((mask,x));assert len(x)==dim
   for i in range(32):
    if mask>>i&1:T[i]=x
  assert len(T)==28 and sum(1<<i for i in T)^raw==2**32-1
  ds.extend([str(j),str(raw),*(en((Fr(a),Fr(b)))for i in sorted(T)for a,b in T[i])]);C.append((raw,rows))
 K=[];P=[]
 for u in json.loads(f.read_text()):
  W=[[tuple(map(Fr,q))for q in row]for row in u];B=ker(W);(K if len(B)<3 else P).append(B)
 assert all(len(b)<=3 for b in P);ds.append(str(len(K)));[ds.extend([str(len(b)),*(en(x)for v in b for x in v)])for b in K];s=subprocess.run([ex[dim]],text=True,input=' '.join(ds),capture_output=True);assert s.returncode==0,(D,s.stderr);found={};ct=Counter()
 for l in s.stdout.splitlines():
  if not l.startswith('REAL'):continue
  j,op,inf,a,b,c,p,q=map(int,l.split()[1:]);v=K[j][0]if len(K[j])==1 else K[j][1]if inf else [add(x,mul(y,(Fr(a,c),Fr(b,c))))for x,y in zip(*K[j])];v=tuple(div(t,next(z for z in v if z!=O))for t in v);assert all(sumq(mul(x,y)for x,y in zip(v,zip(w[::2],w[1::2])))!=O for w in forms),(D,l,'at non-genuine lower-width');found[(p,q,op,v)]=1;ct[(p,q,op)]+=1
 ans=Counter((p,q,op)for p,q,op,v in found);print('TRUE18 D',D,'original projective point/pencil occurrences',ct,'unique full height/shore/open',ans,'planes left',len(P),flush=True)
 out=[{'p':p,'q':q,'open':bool(o),'beta':[[str(a),str(b)]for a,b in v]}for p,q,o,v in found];(f.parent/(m+'_real.json')).write_text(json.dumps(out,separators=(',',':'))+'\n')
 if P:
  ds=[str(len(P))]
  for B in P:
   ds.append(str(N))
   for raw,rows in C:
    vals={};
    for mask,v in rows:
     z=tuple(sumq(mul(x,y)for x,y in zip(a,v))for a in B);vals[z]=vals.get(z,0)|mask
    den=lcm(*(Fr(x).denominator for v in vals for z in v for x in z));ds.extend([str(raw),str(len(vals))])
    for v,mask in vals.items():ds.extend([str(mask),*(str(int(x*den))for z in v for x in z)])
  v=subprocess.run([pl],text=True,input=' '.join(ds),capture_output=True,check=True).stdout;print('TRUE18 REAL PLANE',D,v.strip().splitlines()[-1],flush=True)
if __name__=='__main__':
 with TemporaryDirectory()as s:
  t=Path(s);ex={d:compile1(d,t)for d in [4,5]};pl=t/'pl';subprocess.run(['g++','-O3','-std=c++20','-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',h/'nearfull_grid_extremal_planes.cpp','-o',pl],check=True)
  for f in sorted((h/'original18_fourdef').glob('*_flats.json')):one(f,ex,pl)
