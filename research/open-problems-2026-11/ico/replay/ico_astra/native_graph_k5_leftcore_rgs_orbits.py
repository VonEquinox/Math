from native_graph_k5_cal2_support_atlas import *
z=t/'cal2';Z=json.load((z/'leftCoreProof.json').open());native={v:int(j)for j,v in Z['match'].items()};ar={v:u for u,v in native.items()};GP=[{u:ar[b[j]]for u,j in native.items()}|{-1:-1}for a,b,g in gperm]
def orbit(n,m,q):
 T=set();top=q[:n*m];tail=q[n*m:];p0=[(n,m,top)];
 if n==m:p0.append((n,m,[top[j*m+i]for i in range(n)for j in range(m)]))
 for n,m,src in p0:
  for h in GP:
   rg={};cg={};cells=[-1]*(n*m)
   for j,i in sorted((h[x],i)for i,x in enumerate(src)if x>=0):
    u,v=divmod(i,m);r=rg.setdefault(u,len(rg));c=cg.setdefault(v,len(cg));cells[r*m+c]=j
   T.add(tuple(cells+[h[v]for v in tail]))
 return n,m,min(T)
if __name__=='__main__':
 P0=json.load((z/'leftNativeFinalModels.json').open());orig={orbit(n,m,q):j for j,(n,m,q,use)in enumerate(P0)};out=[];origid=[]
 for n,m in[(3,5),(4,4),(3,6),(4,5)]:
  w={};num=n*m+(9-n-m);R=0
  for line in(z/f'allSlotsRemaining{n}{m}.dat').open():
   a=list(map(int,line.split()));q=a[1:1+num];bounds=[a[1+num+4*k:1+num+4*k+4]for k in range(9)];assert all(len(v)==4 for v in bounds);key=orbit(n,m,q);w.setdefault(key,(n,m,q,bounds));R+=1
  for k,v in w.items():out.append(v);origid.append(orig.get(k,-1))
  print('complete source incl isolated E rows/cols',n,m,R,len(w),'proven prior orbit ids',sorted(orig.get(k,-1)for k in w),flush=True)
 (z/'leftAllSlotModels.json').write_text(json.dumps(out,separators=(',',':')));(z/'leftAllSlotLinks.json').write_text(json.dumps(origid))
