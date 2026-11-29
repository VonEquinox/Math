from polar_rankone_four_line import *
from pathlib import Path
import subprocess,json,os
def qv(v):return [[str(a),str(b)]for a,b in v]
def dd(I,d):
 if not d:return []
 T=sorted(I);p=ref(list(zip(*T)))[0];assert len(p)==d;T=[T[i]for i in p]+[v for i,v in enumerate(T)if i not in p]
 H=[list(v)+[one if u==i else O for u in range(d)]for i,v in enumerate(T[:d])];p,R=ref(H);assert p==list(range(d));K=list(zip(*[r[d:]for r in R]));pp=T+K
 a=' '.join(str(t)for x in pp for b in x for t in b);res=subprocess.run([os.environ.get('ICO_JOINT_DD','/tmp/ico_golden_jointdd')],input=f'{d} {len(T)} '+a+'\n',text=True,capture_output=True,check=True).stdout.splitlines();n,m,nv,_,_=map(int,res[0].split());assert n==d and m==len(T)and len(res)==nv+1;v=[]
 from fractions import Fraction as Q
 for l in res[1:]:
  t=list(map(Q,l.split()));v.append(list(zip(t[::2],t[1::2])))
 return v
def calc(D,ip,pr,B):
 ds=shape(D,pr,B)
 if ds is None:return None
 K,H,Z,ine,si=ds;R=dd(ine,len(K));dol=lambda a,b:sumq(mul(x,y)for x,y in zip(a,b)if x!=O and y!=O)
 masks=[];zz=[];s=len(pr);fixed={l:j for j,l in si}
 for x in R:
  hh=[sum(1<<i for i,row in enumerate(H[l])if sign(dol(row,x))>0)if l in H else 0 for l in range(s)];zz.append(sum(1<<j for j,v in enumerate(Z)if sign(dol(v,x))>0));masks.append(hh)
 zfull=(1<<len(Z))-1;allr=(1<<len(R))-1;assert 2<=s<=5
 by={}
 for l in range(s):
  if l in fixed:continue
  for j in range(32):
   zero=sum(1<<i for i in range(30)if S[i][j]==O);by[l,j]=sum(1<<k for k,r in enumerate(masks)if not(r[l]&zero))
 def valid(a):
  if not a:return False
  z=0;h0=0
  for k,m in enumerate(masks):
   if a>>k&1:z|=zz[k];h0|=sum(1<<l for l in H if m[l])
  return z==zfull and h0==(sum(1<<l for l in H))
 if not valid(allr):return {'p':ip,'possible':False,'dim':len(K),'rays':len(R)}
 seen={allr};todo=[allr];T=[];inc={a for a in by.values()if a}
 while todo:
  a=todo.pop();f=[];sig=0
  for l in range(s):
   if l in fixed:
    j=fixed[l];row=sum(1<<i for i in range(30)if S[i][j]!=O);c=1<<j
   else:
    row=0
    for k,r in enumerate(masks):
     if a>>k&1:row|=r[l]
    c=sum(1<<j for j in range(32)if not(a&~by[l,j]));assert row
   # No marked label may actually touch a genuine absent d when matching the prescribed occupancy.
   c &= ~sum(1<<j for j in D if not(pr[l]>>j&1));f.append([row,c])
  T.append((str(a),f))
  for v in inc:
   g=a&v
   if g not in seen:
    seen.add(g)
    if valid(g):todo.append(g)
 return {'p':ip,'possible':True,'dim':len(K),'rays':len(R),'face_tuples':T}
def main():
 _,_,ms,V=pre([]);p=ref(list(zip(*V)))[0];B=[V[i]for i in p];phys=0;N=Counter()
 for D,size in reps(4):
  pts=[tuple(div(x,F[fs[j]][1])for x in F[fs[j]][0])for j in D];aff=len(ref([diff(u,pts[0])for u in pts[1:]])[0]);P=prlist(D);tout=[]
  if aff!=3:continue
  for ip,pr in enumerate(P):
   if len(pr)!=5 or max(sum(t>>j&1 for t in pr)for j in D)>2:continue
   X=calc(D,ip,pr,B);assert X is not None;tout.append(X);N[X['possible']]+=1;print('D',D,'profile',ip,'dim',X['dim'],'extremal rays',X['rays'],'positive/possible',X['possible'],'joint face tuples',len(X.get('face_tuples',[])),flush=True)
  Path('polar_four_tree_'+('_'.join(map(str,D)))+'.json').write_text(json.dumps({'D':D,'profiles':tout},separators=(',',':'))+'\n')
 print('PASS all affine-independent four-failure target orbits, joint line-tree heights/every edge scale. Profile-level exact support cone outcomes',dict(N),flush=True)
if __name__=='__main__':main()
