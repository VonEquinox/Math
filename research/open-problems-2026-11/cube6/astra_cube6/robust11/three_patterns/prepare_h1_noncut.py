"""Fixed one type-2111 sheet crossing the hole. Separately enumerate all opposed / unilateral / bilateral exceptions among the 26 hole-avoiding sheets."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'pair_mitm_prepare.py').read_text().split("target=[];Qlab=[]")[0])
frow=(1,(1,0,-1,0,0,1,1))
dd,z=frow;F=(x@np.array(z[:6])==dd).astype(int);assert F[3] and 60-u@F==0 and 60-v@F==3 and len({tuple(z[j]for j in g)for g in G})==60
gidx=[j for j,g in enumerate(G)if tuple(z[k]for k in g)==z];baseg=[pm[j]for j in gidx];assert len(gidx)==4
st={};aa=23;bb=22
for m in ['onebil','oneuni','onebiuni']:
 target=[]
 if m in('onebil','oneuni'):
  for i,(l,r)in enumerate(loss):
   if l>aa or r>bb or not(l+r)or((l>0 and r>0)!=(m=='onebil')):continue
   if all(g[i]>=i for g in baseg):target.append([i])
 else:
  for i,(l,r)in enumerate(loss):
   if not l or r or l>aa or not all(g[i]>=i for g in baseg):continue
   for j,(e,f)in enumerate(loss):
    if not f or e or f>bb or not all(g[j]>=j for g in baseg if g[i]==i):continue
    target.append([i,j])
 fn=p/f'pair-mitm-{m}.in';Qlab=[]
 with fn.open('w')as out:
  print(len(A),len(B),len(target),file=out)
  for i in A+B:print(V[i],w(V[i]),w(V[i]^3),*signature(eye[i]),file=out)
  for k,t in enumerate(target):
   a=aa-sum(loss[i][0]for i in t);b=bb-sum(loss[i][1]for i in t);Y=F[V]+D[:,t].sum(axis=1)-11*np.ones(62,dtype=int);print(k,a,b,*signature(Y),file=out);Qlab.append((k,int(a),int(b),[(-1,frow)]+[(i,rows[i])for i in t]))
 (p/f'pair-mitm-{m}-targets.txt').write_text('\n'.join(map(str,Qlab))+'\n');print(m,len(target),'marked orbits',Counter((a,b)for k,a,b,t in Qlab),flush=True)
