"""Affirmative search with one genuine nonunit affine plane. Negative results/timeouts have no proof value."""
from pathlib import Path
from itertools import permutations,combinations,product
import tempfile,random,subprocess,os,sys,json
p=Path(__file__).resolve().parent;d=p.parents[1]/'pair_small_exact';k=int(sys.argv[1]);r=(29*k+11)//12;R0=60*r-145*k;assert R0>=12 and k>1;phase=int(sys.argv[2]);smax=float(sys.argv[3]);lim=int(sys.argv[4]);out=p/'positive_real_spectrum';V=[s for s in range(128)if 1<=s.bit_count()<=3];groups=list(a+b for a in permutations(range(2))for b in permutations(range(2,7)));sh=set()
for l in (p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 z=list(map(int,l.split()));dn=z[0];c=z[1:7]+[2*dn-sum(z[1:7])];cc=tuple(sorted(c));sh.add((dn,cc))
def hit(c,dn,s):return int(sum(c[j]for j in range(7)if s>>j&1)==dn)
J=[];cs=[]
def gen(z,i,v):
 if i==6:cs.append(tuple(1-u for u in v+(z,)))
 else:
  for b in range(z+1):gen(z-b,i+1,v+(b,))
gen(5,0,());rng=random.Random(81255+phase);env={**os.environ,'TARGET_K':str(k),'TARGET_M':str(r)}
with tempfile.TemporaryDirectory()as xx:
 t=Path(xx);cidx=0
 for dn,cc in sorted(sh):
  L=60-sum((0,10,2,1)[s.bit_count()]*hit(cc,dn,s)for s in V)
  if not(12<=L<=R0):continue
  for A in sorted(set(combinations(cc,2))):
   B=list(cc)
   for u in A:B.remove(u)
   c=A+tuple(B);st=[g for g in groups if tuple(c[j]for j in g)==c];vv=[hit(c,dn,s)for s in range(128)];h0=vv[3];z=sum(vv[1<<j]for j in range(7));pp=sum(vv[q]for q in V if q.bit_count()==2);gam=sum(vv[3|1<<j]-vv[1<<j]for j in range(2,7))
   for h in range(h0,1+(R0-L)//2):
    # Only no excess singleton in this positive search.
    rr=R0-L-2*h;fee=3*(h-h0)+gam;U=12*r-27*k-h-12+z+pp;ell=7*k-2*r+2-z
    if fee<0:continue
    d0=t/f'{cidx}.in';cidx+=1;fx=[-sum(vv[q]*(1-2*((q&s).bit_count()%2))for q in V)for s in range(128)];d0.write_text(' '.join(map(str,[h,1,0,rr,ell,U,h-h0,fee,len(st)]))+'\n'+' '.join(map(str,fx))+'\n'+' '.join(map(str,vv))+'\n'+'\n'.join(' '.join(map(str,g))for g in st)+'\n')
    for a,b,c32,e in product(range(1+min(fee//4,1)),range(1+min(fee//3,2)),range(1+min(max(U,0)//7,8)),range(1+min(max(U,0)//4,10))):
     P=U-6*a-2*b-7*c32-4*e;T=rr-2*P;rem=ell-4*a-3*b-3*c32-2*e
     if min(P,T,rem)<0 or 4*a+3*b>fee or rem>2*(r-1-a-b-c32-e) or P>5 or T>12:continue
     sc=abs(e-4)*.55+abs(c32-2)*.4+abs(h-2)*.2+abs(P-1)*.5+abs(T-3)*.25+(a+b)*1.0
     J.append((sc+rng.uniform(0,9),d0,a,b,c32,e,P,T,h,dn,c))
 J.sort();print('selected nonunit actual upper jobs',k,r,R0,len(J),flush=True)
 for it,(_,u,a,b,c32,e,P,T,h,dn,c)in enumerate(J[:lim]):
  hf=t/'HIGH';lf=t/'LOW';A=t/'up';B=t/'lo';A.write_text(f'{u} {a} {b} {c32} {e} {P} {hf}\n');B.write_text(f'{u} {hf} {lf}\n')
  try:
   v=subprocess.run([d/'bin/high',A],env=env,timeout=smax,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
   if v.returncode:continue
   v=subprocess.run([d/'bin/low',B],env=env,timeout=smax*5,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  except subprocess.TimeoutExpired:continue
  if v.returncode==7:
   ids=list(map(int,next(l for l in lf.read_text().splitlines()if l.startswith('TRUE')).split('original ids')[-1].split()));C=[(dn,c)]+[(1,cs[i])for i in ids];hs=[sum(hit(xx,dd,i)for dd,xx in C)for i in range(64)];assert len(C)==r and hs[0]==0 and hs[3]==h and min(hs[i]for i in range(1,64)if i!=3)>=k
   f=out/f'{"strict"if h==0 else "free"}-k{k}-m{r}.json';f.write_text(json.dumps(dict(k=k,m=r,actual_h=h,group='one native nonunit profile',planes=C,hits=hs),separators=(',',':')));print('NATIVE',k,r,h,it);break
  if it%50==0:print('pass',it,flush=True)
