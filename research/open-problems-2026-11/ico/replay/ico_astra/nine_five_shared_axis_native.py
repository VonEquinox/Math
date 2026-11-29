"""Two distinct actual doubled axes require their role-specific native pairs to be coherent on one exterior/ideal pencil per axis, including all genuine off-common marks. Look up the second orientation, and when it too has three pairs test the same exact real five-height boxes on the switched axis. This does not presume symmetry of the unknown extension."""
from nine_five_overlapping_roles import *
from original_balanced_low_endpoint import G
from itertools import combinations
def go():
 R=json.loads((h/'ten_seven_box_all.json').read_text());Q0={tuple(map(int,s.split()))for s,q in R.items()if q[0]=='open'};Dset={k[:4]for k in Q0};G0=[tuple(g[i+32]for i in range(30))for g in G];maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];poles={}
 for ig,p in enumerate(maps):
  for a,b in combinations([(j,k)for j,k in enumerate(p)if k>=0],2):poles.setdefault(tuple(sorted((a,b))),set()).add(ig)
 def canon(d,P,exclusive):
  V=[]
  for g in G0:
   D=tuple(sorted(g[i]for i in d))
   if D not in Dset:continue
   W=[(g[i],g[j])for i,j in P];rev=[(j,i)for i,j in W];t=min(tuple(sorted(W)),tuple(sorted(rev)));use=W if tuple(sorted(W))==t else rev;V.append(((*D,*(j for p in t for j in p)),t.index(use[exclusive])))
  if not V:return None
  m=min(k for k,s in V);return m,{s for k,s in V if k==m}
 ct=Counter();open1=set();open2=set();n12=0;fn=h/'nine_five_overlap_quota';rr=[]
 for k in sorted(Q0):
  D=k[:4];P=tuple(zip(k[4::2],k[5::2]));S=set(k)
  for s in range(3):
   fd=fn/('_'.join(map(str,[*k,s]))+'.json');st=json.loads(fd.read_text())['status'] if fd.exists()else'pending';p=[i for i in range(3)if i!=s];u,v=p;j,t=P[u];i,l=P[v];base=[(j,i),(t,l)];m=poles.get(tuple(sorted(base)),set());assert len(m)<=1
   if not m:ct['no pole']+=1;continue
   pp=maps[next(iter(m))];nm=[(i,pp[i])for i in D if pp[i]in D];assert len({j for f in nm for j in f})==2*len(nm)
   if st=='strict' or st=='none':ct['native seven roles closed']+=1;continue
   if len(nm)>=2:n12+=1;open2.add((k,s,tuple(nm)));rr.append((2,k,s,base,nm))
   for cp in nm:
    U=[*base,cp];d=sorted(S-{j for f in U for j in f});z=canon(d,U,2)
    if z is None or z[0]not in Q0:ct['other real box closes']+=1;continue
    m0,si=z;assert si
    other_st=[]
    for r in si:
     f=fn/('_'.join(map(str,[*m0,r]))+'.json');other_st.append(json.loads(f.read_text())['status']if f.exists()else'pending')
    if any(x in('strict','none')for x in other_st):ct['second role bound']+=1;continue
    open1.add((k,s,cp));rr.append((1,k,s,base,[cp]))
 print('native 9-mask common positive plane, three-vs-one/two further heavy pencils',ct,'case 1+1 possible',len(open1),'case 1+2 possible',len(open2),flush=True);(h/'nine_five_shared_role_residual.json').write_text(json.dumps(rr,separators=(',',':'))+'\n')
if __name__=='__main__':go()
