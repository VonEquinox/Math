import json,pathlib,sys,shutil,collections
sys.path.insert(0,'ico_mining')
from reflection_search import G
prev=pathlib.Path('/tmp/root_right_m7_lowgap_first28')
A=json.load(open(prev/'polar_switch_centers.json'))
def image(g,mask):return sum(1<<g[i] for i in range(32)if(mask>>i)&1)
def key(x):return tuple(x['w']),tuple(x['s']),tuple(x['F'])
index={key(x):i for i,x in enumerate(A)}
assert len(index)==len(A)
rows=[]
for g in G:
 perm=[]
 for x in A:
  w=[-1]*32;s=[0]*30
  for i,j in enumerate(x['w']):
   if j>=0:w[g[i]]=g[j]
  for i,val in enumerate(x['s']):s[g[32+i]]=val
  perm.append(index[(tuple(w),tuple(s),tuple(image(g,z)for z in x['F']))])
 rows.append(perm)
allrep=sorted({min(r[i]for r in rows)for i in range(len(A))})
stab={str(i):sorted({min(r[j]for r in rows if r[i]==i)for j in range(len(A))}) for i in allrep}
source=json.load(open('/tmp/root_right_m7_atlas_prefilter.json'))
old=set(json.load(open('/tmp/root_m7_double_sieve.json'))['ruled'])
by={x['id']:x for x in source}
scan=json.load(open('/tmp/root_right_m7_lowgap_pair_calibrated_scan.json'))
print('orbits',len(allrep),'scan',collections.Counter((n,b)for i,n,b,m in scan))
def make(ids,out):
 out=pathlib.Path(out);out.mkdir(exist_ok=True)
 H=[None]*(max(ids)+1);meta={}
 for i in ids:
  x=by[i];H[i]=x;C=x['C'];N=len(C);D=x['R']['D'];V=x['R']['v'];B=[];off=0
  for q,k in zip(D,V):
   for side in(range(off,off+k),range(off+k,off+q)):
    if len(side)>1:
     p,j=side[:2];t=sum(bool(c&(1<<p))for c in C)-(N-32)
     if t>=3:B.append((p,j,t))
   off+=q
  B.sort(key=lambda z:(-z[2],z[0],z[1]))
  bnk=[{'p':p,'q':q,'t':t,'K':[i for i in (allrep if j==0 else range(len(A))) if A[i]['n']>=t]}for j,(p,q,t)in enumerate(B)]
  meta[i]={'banks':bnk,'stabilizer':{str(k):[x for x in stab[str(k)] if A[x]['n']>=B[1][2]] for k in bnk[0]['K']} if len(B)>1 else {}}
 json.dump(H,open(out/'right7_m5_shapes.json','w'),separators=(',',':'))
 json.dump(meta,open(out/'polar_switch_meta.json','w'),separators=(',',':'))
 open(out/'ids','w').write(' '.join(map(str,ids)))
 for f in ['polar_switch_centers.json','square_cap.json']:shutil.copyfile(prev/f,out/f)
if __name__=='__main__':
 n,b,g=map(int,sys.argv[1:4])
 L=[i for i,n0,b0,m in scan if n0==n and b0==b and i not in old]
 print('scoped count',n,b,len(L))
 for k in range(0,len(L),g):make(L[k:k+g],f'/tmp/root_m7_N{n}_B{b}_{k//g:03}')
