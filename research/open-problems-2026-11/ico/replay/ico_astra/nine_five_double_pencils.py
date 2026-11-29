"""Original nine-direction four-extra-positive-lines profile, all twelve short circuits true. Enumerate two genuine native oriented external pencils sharing a planar true 2x2. The two extra pairs of each pencil yield genuine contracted four-defect supports for the other. Genuine target H3 only; off-square vertices all distinct."""
from nine_five_true_three_k24 import *
from native_four_defect_orbits import get as d4
from ten_seven_three_pair_box import prepare,propose,scale
from itertools import permutations
from collections import Counter
def gen():
 Ds=d4();Gp=[tuple(g[i+32]for i in range(30))for g in G];all4={tuple(sorted(g[j]for j in d))for d,n,r in Ds for g in Gp};maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]]
 maps=[tuple((j,k)for j,k in enumerate(m)if k>=0)for m in maps];J={}
 for i,mp in enumerate(maps):
  if len(mp)<4:continue
  for z in combinations(mp,2):J.setdefault(tuple(z),[]).append(i)
 data=set();hist=Counter()
 def key(A,B,S):
  # Local normalization for swapping either twin labels or the two outside lines within a pencil. Keep the two axes distinguished for proof simplicity.
  def opts(A,B,S):
   for sa in(0,1):
    for sb in(0,1):
     a0=tuple(sorted(((v,u)if sa else(u,v))for u,v in A));b0=tuple(sorted(((v,u)if sb else(u,v))for u,v in B));U=tuple(S[(i^sa)*2+(j^sb)]for i in range(2)for j in range(2));yield (*U,*(v for p in a0 for v in p),*(v for p in b0 for v in p))
  return min(opts(A,B,S))
 for d,n,r in Ds:
  D=set(d);st=set();gs=[g for g in Gp if {g[j]for j in D}==D]
  for b0 in permutations(d):
   B0=tuple(sorted((tuple(b0[:2]),tuple(b0[2:]))))
   for i0 in J.get(B0,[]):
    BP=[p for p in maps[i0]if not(D&set(p))]
    for Q in combinations(BP,2):
     (s00,s01),(s10,s11)=Q;S=(s00,s01,s10,s11)
     A0=tuple(sorted(((s00,s10),(s01,s11))))
     for i1 in J.get(A0,[]):
      AP=[p for p in maps[i1]if not((D|set(S))&set(p))]
      for A1 in combinations(AP,2):
       dc=tuple(sorted(i for p in A1 for i in p))
       if dc not in all4:continue
       tt=min(key(tuple((g[i],g[j])for i,j in A1),tuple((g[i],g[j])for i,j in B0),tuple(g[i]for i in S))for g in gs);st.add(tt)
  data|=st;hist[d]=len(st)
 print('physical complete two-pencil + all12 genuine native source orbit census, fixed physical first defect-set representatives',hist,'patterns',len(data),flush=True);return sorted(data)
def getboxes():
 # Exact canonically oriented per-pole equations plus both signed orientations. Calibrate any native common square by fixing its (0,0) scalar to 1.
 from ten_seven_three_pair_box import ref,U,div,sign,sub,mul,neg
 pts=[tuple(tuple(map(F,z))for z in p)+(U,)for p in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']];maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];L={}
 for mp in maps:
  pairs=[(i,j)for i,j in enumerate(mp)if j>=0]
  if len(pairs)<4:continue
  (i,j),(k,l)=pairs[:2];m=ref([[b,c,neg(d),a]for a,b,c,d in zip(pts[i],pts[j],pts[k],pts[l])])[1][0][-1];dd=tuple(sub(x[i],mul(m,x[j]))for x in SS);ss={}
  for i,j in pairs:
   ix=next(n for n,x in enumerate(SS)if x[j]==O and x[i]!=O);la=div(dd[ix],SS[ix][i]);assert sign(la)>0;ss[i,j]=la
  for pp in combinations(pairs,2):L[tuple(sorted(pp))]=(ss,dd)
 return L
def onefull(K,data):
 s00,s01,s10,s11,*z=K;as0=tuple(zip(z[:4:2],z[1:4:2]));bs0=tuple(zip(z[4::2],z[5::2]));ac=((s00,s10),(s01,s11));bc=((s00,s01),(s10,s11));D=tuple(sorted(j for p in bs0 for j in p));D1=tuple(sorted(j for p in as0 for j in p));V=[];js=[]
 for p,c,ex,d in [(ac[0],ac,as0,D),(bc[0],bc,bs0,D1)]:
  mp,delta=data[tuple(sorted(c))];c0=mp[p];delta=tuple(div(t,c0)for t in delta);lo=tuple(v if sign(v)>0 else O for v in delta);hit=c+ex;up=tuple(min((mul(div(mp[t],c0),a[t[0]])for t in hit),key=keyq)for a in SS);V.append((*up,*map(neg,lo)));js.append(d)
 H0,L0,_=prepare(js[0]);H1,L1,_=prepare(js[1]);n,m=len(H0[0]),len(H1[0]);cross=[a[s00]for a in SS];M=[r+[0]*m for r in H0]+[[0]*n+r for r in H1]+[a+b for a,b in zip(H0[:32],H1[:32])];b=tuple((*V[0],*V[1],*cross));L=[a+[0]*m for a in L0]+[[0]*n+a for a in L1];g=propose(M,L,np.asarray(M,dtype=float),b);return pack(g)
def go():
 S=gen();data=getboxes();R={};ct=Counter()
 for i,k in enumerate(S):
  G=onefull(k,data);R[' '.join(map(str,k))]=G;ct[G[0]]+=1
  if i%100==0:print('genuine joint two native four-chord boxes plus shared label at square',i,ct,flush=True)
 (h/'nine_five_coupled_double_pencil_boxes.json').write_text(json.dumps(R,separators=(',',':'))+'\n');print('PASS all full twelve true native marks, both exact real brackets and shared common-source bound',ct,flush=True)
if __name__=='__main__':go()
