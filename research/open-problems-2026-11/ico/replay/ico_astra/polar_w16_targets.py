"""Independent necessary NMF target for every real balanced rank-5 width-16 realization. k=2: all 16 canonical rays, hence intrinsic cone facets. k=3: at least 14 specific rays held simultaneously with the two unaccounted physical target columns. Use only the 30 coordinate nonnegativities (i.e., facets valid for EVERY possible added point), NEVER the extra facets of the 15-point hull."""
from polar_balanced15_polytope import *
from refined_cnf import encode
import gzip,tempfile,hashlib,os
ca=h.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical'
def fac(H):
 iv=ref(H)[0];assert len(iv)==5;X=[[v[i]for i in iv]for v in H];M={}
 for ss in combinations(range(len(X)),4):
  p=ker([X[i]for i in ss]);assert len(p)>0
  if len(p)!=1:continue
  v=[sumq(mul(x,y)for x,y in zip(u,p[0]))for u in X];signs=set(map(sign,v))
  if 1 in signs and -1 in signs:continue
  if -1 in signs:v=[neg(x)for x in v]
  z=sum(1<<j for j,x in enumerate(v)if x==O);a=next(x for x in v if x!=O);v=[div(x,a)for x in v];assert z not in M or M[z]==v;M[z]=v
 return [M[z]for z in sorted(M)]
def target16(k):
 x=json.loads((h/f'polar_cutgraph_{k}.json').read_text());vv=[[tuple(map(Q,v))for v in u]for u in x['heights']];E=x['edges'];rr=x['omitted'];assert len(rr)==1
 if k==2:
  assert rr==[0]and len(vv)==16;B=fac(vv)
 else:
  mask=rr[0];assert mask.bit_count()==1 and len(vv)==15
  upd=[j for j,e in enumerate(E)if any(mask>>n&1 for n in e)];assert len(upd)==2
  X=[q for j,q in enumerate(vv)if not(mask>>j&1)]+[[r[j]for r in SS]for j in upd];B=list(map(list,zip(*X)))
 assert all(sign(v)>=0 for r in B for v in r)
 return B
def go(k):
 B=target16(k);L=[(i,j)for i,row in enumerate(B)for j,v in enumerate(row)if v!=O];C=[[b for b,(s,t)in enumerate(L[:c])if B[s][j]==O or B[i][t]==O]for c,(i,j)in enumerate(L)];stream=str(len(L))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(C));p=subprocess.run(['/tmp/ico_gfool2','12','8000000'],input=stream,text=True,capture_output=True,check=True).stdout.split();an=[L[int(i)]for i in p[3:]];assert all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(an,2));print('type',k,'shape',len(B),len(B[0]),'nonzero',len(L),'anchor',an,flush=True)
 f=h/f'polar_balanced16_c{k}_refined.drat.gz';cn=Path(f'/tmp/ico_w16_{k}.cnf');pf=Path(f'/tmp/ico_w16_{k}.drat');encode(B,11,cn,an,private=True,close=True,extras=False)
 p=subprocess.run([ca,'-q','-t','1050',cn,pf],stdout=subprocess.PIPE,text=True);print('solver',p.returncode,p.stdout[:200],flush=True)
 if p.returncode==20:
  dt=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True);assert 's VERIFIED' in dt.stdout;print(dt.stdout,flush=True);f.write_bytes(gzip.compress(pf.read_bytes(),compresslevel=4));print('PASS',k,'all candidate 16-height source sets in this cut type excluded',flush=True)
if __name__=='__main__':go(int(sys.argv[1]))
