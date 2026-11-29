"""Exact necessary integer coordinates of a four-cut graph's noncut columns. Actual full cuts after each 1,2,3,4 forest merge are counted; signed coverage is compressed to orbits only by addition, never assuming invariance of an actual solution."""
from pathlib import Path
from functools import cache
from collections import Counter
from itertools import permutations,combinations
import numpy as np,sys,json,os
from seven19_layers import signatures
from seven19_graph_transfer import forbidden_fold
from seven_pack_sat import charges,Q as charge_table
from math import gcd
F=list(combinations(range(8),2));allx=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int16)
def columns(g,Table,pr,out):
 H=signatures();I=[tuple(map(int,l.split()[:4]))for l in Path(Table).read_text().splitlines()];J=[(list(map(int,a.split())),[tuple(map(int,h.split(':')))for h in b.split()])for a,b in (l.split('|')for l in Path(pr).read_text().splitlines())];ids=sorted({i for _,l in J for i,n in l});E=[F[j]for j in range(28)if g>>j&1];marked=tuple(map(int,os.environ.get('SEVEN_MARKED_LABELS','')));orbit=[p for p in permutations(range(8))if all(p[j]==j for j in marked)and {tuple(sorted((p[i],p[j])))for i,j in E}==set(E)];lv=lambda s:min(s.bit_count(),8-s.bit_count());ptset=set(range(1,128));PO=[]
 while ptset:
  s=min(ptset);b=sorted({min(v:=sum(1<<p[i]for i in range(8)if s>>i&1),255^v)for p in orbit});ptset-=set(b);PO.append(b)
 D=np.array([7-sum(((s>>i)^(s>>j))&1 for i,j in E)for s in range(1,128)]);d=[sum(D[s-1]for s in b)for b in PO];C=np.array([np.isin(range(1,128),b)for b in PO],dtype=np.int16).T;subset=[t for z in range(1,len(E)+1)for t in combinations(E,z)];subs=set(subset);CO=[]
 while subs:
  s=min(subs,key=lambda a:(len(a),a));o=sorted({tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))for p in orbit});subs-=set(o);CO.append([subset.index(t)for t in o])
 # Restrict labelings to sorted equal-neighbour twin blocks, a subgroup of graph automorphisms preserving all features; not an invariant solution assumption.
 def twin(i,j):return {tuple(sorted((j if a==i else i if a==j else a,j if b==i else i if b==j else b)))for a,b in E}==set(E)
 tw=[(i,j)for i,j in combinations(range(8),2)if i not in marked and j not in marked and twin(i,j)];Q=[];target_per=[]
 for s in subset:
  groups=[{i}for i in range(8)]
  for i,j in s:
   a=next(u for u in groups if i in u);b=next(u for u in groups if j in u);
   if a is not b:groups.remove(a);groups.remove(b);groups.append(a|b)
  Q.append(np.array([[i in b for b in groups]for i in range(8)],dtype=np.int16));dim=len(groups)-1;z=sum(any(i in b and j in b for b in groups)for i,j in E);mm=19-z
  if dim==6:cc=int(os.environ.get('SEVEN_SIX_TRUE_CUTS',6));assert mm==18
  elif dim==5:cc=7 if os.environ.get('SEVEN_NO_SIXCUT_LIFT') else 6;assert mm==17
  elif dim==4:cc=max(0,55-3*mm)
  elif dim==3:cc=max(0,50-3*mm)
  elif dim==2:cc=max(0,21-mm)
  else:raise ValueError('not a four- or five-cut graph')
  if os.environ.get('SEVEN_MATCH_PERSIST') and len({i for e in s for i in e})==2*len(s):cc=max(cc,len(E)-len(s)+len(s)*max(0,8-len(E)))
  target_per.append(max(0,cc-(len(E)-z)))
 # Lower bounds for additional true cuts, per restriction (remaining original cuts may be repeated, which is harmless).
 d+=[sum(target_per[j]for j in co)for co in CO];C6=[c for c in CO if len(subset[c[0]])==1];d+= [-2*len(c)for c in C6];L=[lv(b[0])-1 for b in PO]
 forb=forbidden_fold(g);qb=np.array([[(v>>i)&1 for v in forb]for i in range(1,128)],dtype=np.int16);O={};meta={}
 extra=None
 if os.environ.get('SEVEN_MORE_SIX_GRAPH'):
  from seven19_sixgraph_features import SixFeatures
  extra=SixFeatures(E,orbit);d+=extra.rhs.tolist()
 more=None
 if os.environ.get('SEVEN_FULL_DIAGONALS'):
  from seven19_allfold_features import FoldFeatures
  more=FoldFeatures(E,orbit);d+=more.rhs.tolist()
 double=None
 if os.environ.get('SEVEN_DOUBLE_GRAPH'):
  from seven19_double_cut_features import DoubleFeatures
  double=DoubleFeatures(E,orbit);d+=double.rhs.tolist()
 strong5=bool(os.environ.get('SEVEN_SEVERE_PAIR'));CN=[c for c in CO if len(subset[c[0]])==2]
 if strong5:
  from five17_multiresource import val as severe5val
  d+=[len(c)*((10 if os.environ.get('SEVEN_NO_SIXCUT_LIFT') else 9)-2*(len(E)-2)) for c in CN]
 # Every feature is a sum on graph-stabilizer orbits; so actual single columns can be represented by their canonical orientation. This does NOT require a multiset of columns to be invariant. The regular digit-word action depends only on multiplicities; cache it independently of the coefficient values.
 legacy=bool(os.environ.get('SEVEN_LEGACY_PERMS'))
 @cache
 def words(mult):
  seq=tuple(i for i,n in enumerate(mult)for _ in range(n));u=np.array(sorted(set(permutations(seq))),dtype=np.int8)
  if not legacy:
   d0=9**np.arange(7,-1,-1,dtype=np.int64);code=u@d0
   # Lex-minimal label sequence in each actual orbit; test all automorphisms, but only against as-yet-minimal rows.
   for perm in orbit:
    if tuple(perm)==tuple(range(8)):continue
    keep=code<=u[:,perm]@d0;u=u[keep];code=code[keep]
  else:
   mask=np.ones(len(u),dtype=bool)
   for l,r in tw:mask&=u[:,l]<=u[:,r]
   u=u[mask]
  return u
 @cache
 def charge_lut(d,sortedrow):
  if not sortedrow:return
  types=tuple(sorted(set(sortedrow)));t=len(types);lo=min(types);z=np.zeros((max(types)-lo+1,)*2,dtype=np.int8)
  for k,x in enumerate(types):
   for y in types[k:]:
    r=list(sortedrow);r.remove(x)
    if y not in r:continue
    r.remove(y);r.append(x+y);b0=(int(d),)+tuple(sorted(r));gg=gcd(*b0);z[x-lo,y-lo]=z[y-lo,x-lo]=charge_table[tuple(b//gg for b in b0)]
  return lo,z
 def pack(row,j,keep=False):
  d=row[0,0] if len(row)else 0;a=row[:,1:];inc=(allx@a.T==d).T.astype(np.int16);v=inc@C;ok=np.all(inc@qb>0,axis=1);Cfs=[]
  S5=[None]*len(Q)
  for jj,(b,ff) in enumerate(zip(Q,subset)):
   z=a@b;zs=np.sort(z,axis=1);Cfs.append(np.all(zs[:,:-2]==0,axis=1)&np.all(zs[:,-2:]==d,axis=1))
   if len(ff)==2:
    if strong5:
     if legacy:S5[jj]=np.fromiter((severe5val(int(d),tuple(map(int,s)))for s in zs),dtype=np.int16)
     else:
      uq,back=np.unique(zs,axis=0,return_inverse=True);S5[jj]=np.array([severe5val(int(d),tuple(map(int,q)))for q in uq],dtype=np.int16)[back]
    mask=np.array([[(v>>i)&1 for i in range(6)]for v in range(1,64)],dtype=np.int16);ok&=np.any(mask@z.T==d,axis=0)
  CS=np.array(Cfs).T;R6=np.stack([CS[:,c].sum(axis=1) for c in CO],axis=1)
  if legacy:Z=np.array([charges(tuple(r),E)for r in row],dtype=np.int8)
  else:
   lo,tab0=charge_lut(int(d),tuple(sorted(map(int,a[0]))));Z=np.stack([tab0[a[:,u]-lo,a[:,v]-lo]for u,v in E],axis=1)
  ok&=np.max(Z,axis=1)<2
  Z0=np.stack([-(Z[:,c]>0).sum(axis=1)for c in C6],axis=1)
  vv=np.c_[v,R6,Z0] if extra is None else np.c_[v,R6,Z0,extra.features(inc)]
  if more is not None:vv=np.c_[vv,more.features(inc)]
  if double is not None:vv=np.c_[vv,double.features(a,int(d))]
  if strong5:vv=np.c_[vv,np.stack([sum(S5[j]for j in c)for c in CN],axis=1)]
  return vv[ok],row[ok],inc[ok],CS[ok],Z[ok]
 PP=[(list(map(int,e)),[(i,n)for i,n in l])for e,l in J];dest=Path(out);tmp=dest.with_suffix(".part-geometry");j0=dict(graph=g,autos=len(orbit),layers=L,point_groups=PO,fold_groups=CO,edges=E,target=list(map(int,d)),profiles=PP);nr=0;bb=0
 sourceprice=os.environ.get('SEVEN_GROUP_PRICE');calcW=None
 if sourceprice:
  pricejson=json.load(open(sourceprice));assert int(pricejson['graph'])==g;calcW=np.array(pricejson['weights'],dtype=np.int32);calcLo={int(i):np.array(v,dtype=np.int32) for i,v in pricejson['bounds'].items()};assert calcW.min()>=0 and calcW.max()*127<2**30
 record=bool(os.environ.get('SEVEN_FIBER_ORIENTATIONS'));binonly=bool(os.environ.get('SEVEN_PACKED_ONLY'));mrec={};offsets={};wbin=None
 if binonly:wbin=dest.with_suffix('.partial-native').open('wb')
 # Write one signature at a time. Sorting native signed-int vectors gives exactly the old canonical option IDs, but no 100k Python tuples are kept in RAM.
 with tmp.open('w')as fp:
  if not binonly:fp.write(json.dumps(j0,separators=(',',':'))[:-1]+',"options":{')
  sep=''
  for i in ids:
   ss=set();hh={}
   for d0,*a in H[I[i]]:
    cnt=Counter(a);vals=sorted(cnt);z=np.array(vals,dtype=np.int16)[words(tuple(cnt[i]for i in vals))]
    for lo in range(0,len(z),1000):
     row=np.c_[np.full(min(1000,len(z)-lo),d0,dtype=np.int16),z[lo:lo+1000]]
     if calcW is not None:
      h0=(row[:,1:]@allx.T==d0).astype(np.int32);row=row[np.all(h0@calcW.T>=calcLo[i],axis=1)]
      if not len(row):continue
     val,raw,hit,_,_=pack(row,i)
     if len(val):
      assert val.min()>=-127 and val.max()<=127
      aa=np.ascontiguousarray(val,dtype='int8');ss.update(a0.tobytes() for a0 in aa)
      if record:
       for ao,rr,mask in zip(aa,raw,np.packbits(hit,axis=1,bitorder='little')):
        hh.setdefault(ao.tobytes(),set()).add(tuple(map(int,rr)))
   if ss:
    b=np.frombuffer(b''.join(ss),dtype='int8').reshape(-1,len(d));order=np.lexsort(b.T[::-1]);opts=b[order]
   else:opts=[]
   if record:mrec[str(i)]=[sorted(hh[oo.tobytes()])for oo in opts]
   if binonly:
    offsets[str(i)]=[nr,nr+len(opts)]
    if len(opts):opts.tofile(wbin)
   else:
    fp.write(sep+'"'+str(i)+'":');json.dump(opts.tolist()if len(opts)else[],fp,separators=(',',':'));sep=','
   nr+=len(opts)
   if i==1128:bb=len(opts)
  if not binonly:fp.write('}}')
  else:fp.write('{"format":"use packed row atlas"}')
 if binonly:
  wbin.close();os.replace(wbin.name,dest.with_suffix('.i8'));j0['offs']=offsets;dest.with_suffix('.packed').write_text(json.dumps(j0,separators=(',',':')))
 if record:
  import gzip
  with gzip.open(dest.with_suffix('.fiber.gz'),'wt')as ff:json.dump({'autos':orbit,'source':mrec},ff,separators=(',',':'))
 os.replace(tmp,dest);print(g,'auto',len(orbit),'native orbit count',len(PO),'coord',len(d),'summed options',nr,'B',bb,flush=True)
if __name__=='__main__':columns(int(sys.argv[1]),*sys.argv[2:])
