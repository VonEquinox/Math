"""Two pure double axes, two exclusive lines each, exactly one of the four genuinely native common contacts missing. The missing fourth corner is allowed ANY point in P, NOT required to be native or distinct. The three given corners uniquely calibrate both oriented pole scales at their common marked corner. The common original height is constrained nonnegative."""
from nine_five_double_pencils import *
from ten_seven_center3_real_faces import tables
from functools import lru_cache
import inspect
def geo():
 s=inspect.getsource(getboxes).replace('def getboxes():','def fewer():').replace('len(pairs)<4','len(pairs)<3');aux={};exec(s,globals(),aux);return aux['fewer']()
def extended(D,near,far,fullpairs,tab):
 F,flip,_=tab;return F(zero(near))&F(zero(far))&__import__('functools').reduce(int.__and__,[flip(F(zero(e)))for e in fullpairs])
def chart():
 ds=d4();GS=[tuple(g[32+i]for i in range(30))for g in G];g0={tuple(sorted(g[i]for i in d)):(d,tuple(g.index(i)for i in range(30)))for d,np,r in ds for g in GS};raw=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];ids={};geo0=geo()
 for a,mp in enumerate(raw):
  ps=[(j,k)for j,k in enumerate(mp)if k>=0]
  if len(ps)<3:continue
  for pp in combinations(ps,2):ids[pp]=a
 @lru_cache(None)
 def options(d):
  res=set()
  for p in permutations(d):
   a=tuple(sorted((tuple(p[:2]),tuple(p[2:]))))
   if a in ids:res.add((a,ids[a]))
  return res
 @lru_cache(None)
 def table(d):return tables(tuple(d))
 def check0(d,near,far,full):
  rep,g=g0[tuple(d)];return extended(rep,list(map(g.__getitem__,near)),list(map(g.__getitem__,far)),[(g[a],g[b])for a,b in full],table(rep))
 @lru_cache(None)
 def hemi(A,B,k):
  p,dd=geo0[A];q,df=geo0[B];a=next(x for x in p if x[0]==k);b=next(x for x in q if x[0]==k);d=tuple(div(v,p[a])for v in dd);e=tuple(div(v,q[b])for v in df);t=tuple(sub(sub(r[k],s),z)for r,s,z in zip(SS,d,e));return all(sign(v)>=0 for v in t)and any(sign(v)>0 for v in t)
 cnt=Counter();R=set();cntd={}
 for D,n,rank in ds:
  DD=set(D);st=set();stab=[g for g in GS if {g[i]for i in D}==DD];cd=Counter()
  for d1 in g0:
   D1=set(d1)
   if D1&DD:continue
   for B0,ipB in options(D):
    for A0,ipA in options(d1):
     a,b=raw[ipA],raw[ipB]
     for k in range(30):
      y=b[k];x=a[k];S=(k,y,x)
      if min(S)<0 or len(set(S))!=3 or set(S)&(DD|D1):continue
      cd['commuting L literal']+=1
      if not hemi(A0,B0,k):continue
      cd['physical inner missing point']+=1
      if not check0(D,[k,y,*[j for j,i in A0]],[x,*[i for j,i in A0]],[(k,x),*A0]):continue
      if not check0(d1,[k,x,*[j for j,i in B0]],[y,*[i for j,i in B0]],[(k,y),*B0]):continue
      cd['dual true phase']+=1
      def key(g):
       aa=sorted((g[j],g[i])for j,i in A0);bb=sorted((g[j],g[i])for j,i in B0);return(g[k],g[y],g[x],*(i for r in aa for i in r),*(i for r in bb for i in r))
      st.add(min(key(g)for g in stab))
  if st or cd:print('two source axes three genuine square corners',D,cd,'rooted native classes',len(st),flush=True)
  cnt.update(cd);R|=st
 print('total two-source native L shapes',cnt,'labelled good among admissible global frames',len(R),flush=True);return R,geo0
def model(z,data):
 p00,p01,p10,*rr=z;A0=tuple(zip(rr[:4:2],rr[1:4:2]));B0=tuple(zip(rr[4::2],rr[5::2]));D=tuple(sorted(j for a in B0 for j in a));db=tuple(sorted(j for a in A0 for j in a));info=[]
 for P,j in ((A0,p10),(B0,p01)):
  b,dt=data[P];t=b[(p00,j)];d=tuple(div(q,t)for q in dt);ls={e:div(b[e],t)for e in P};w=next(i for i,r in enumerate(SS)if r[p00]==O and r[j]!=O);op=div(neg(d[w]),SS[w][j]);assert sign(op)>0;info.append((d,ls,op))
 left=[];M=[];Ls=[]
 for i,(P,other,d0)in enumerate(((A0,p01,D),(B0,p10,db))):
  d,ls,op0=info[i];oo=info[1-i][2];lo=tuple(neg(x)if sign(x)>0 else O for x in d);up=tuple(min([r[p00],mul(oo,r[other]),*(mul(ls[e],r[e[0]])for e in P)],key=keyq)for r in SS);left.extend((*up,*lo));H,L,_=prepare(d0);M.append(H);Ls.append(L)
 n,m=len(M[0][0]),len(M[1][0]);C=[r+[0]*m for r in M[0]]+[[0]*n+r for r in M[1]]+[a+b for a,b in zip(M[0][:32],M[1][:32])];L=[r+[0]*m for r in Ls[0]]+[[0]*n+r for r in Ls[1]];left.extend(r[p00]for r in SS);return C,L,tuple(left)
def go():
 V,geo0=chart();R={};ct=Counter()
 for i,z in enumerate(sorted(V)):
  C,L,b=model(z,geo0);g=pack(propose(C,L,np.asarray(C,float),b));R[' '.join(map(str,z))]=g;ct[g[0]]+=1
  if i%200==0:print('three-corner shared native capacity',i,ct,flush=True)
 print('PASS all actual three assigned corners with unmarked fourth allowed inside closed P',ct,flush=True);(h/'nine_five_L_double_boxes.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
if __name__=='__main__':go()
