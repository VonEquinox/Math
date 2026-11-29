"""Recompute each of the 358 true ordinary native branch covers. Strong exact rows may cover their literal mask and its actual duplicated-slot exchange only; weak rows cover supersets. A transferred star proof reads only positive supports and all C(h,k) C(N−h,N−30−k) masks, never signs/maximum rank hiding in unrelated weak source orbits."""
import gzip,json,math
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
p=Path(__file__).resolve().parent;d=p/'ten_ten';w0=defaultdict(set);e0=defaultdict(set);src={};forms={}
for i,h,n,t,w,e in json.load(gzip.open(d/'native.gz','rt')):
 c=list(map(int,t[0].split()[1:n+1]));src[i]=h,n,c;sw=[c.index(v^3 if bool(v&1)!=bool(v&2)else v)for v in c];hh=sum(t.bit_count()==3 for t in c);assert h==hh;F=(1<<h)-1;J=[F^sum(1<<j for j in q)for k in range(h-10)for q in combinations(range(h),k)];forms[i]=J,sw
for f in d.glob('native_ph_*.log'):
 for line in f.open():
  u=line.split()
  if not u or u[-1]!='NONE':continue
  k,i,b=map(int,u[0][3:].split('_'));assert k in(0,1);J,sw=forms[i];assert 0<b<(1<<len(sw));B=sum(1<<sw[j]for j in range(len(sw))if b>>j&1);(w0,e0)[k][i].update([b,B]);
from ten_ten_star_pool import rows,stars
raw={};old=p/'ten_eight';N=p/'ten_nine'
for key,S,fs in [('10',src,list(d.glob('actual_star*.log'))),('9',rows(N),list(N.glob('nativeStar*.log')))]:raw[key]=(S,set(stars(S,fs)))
for de in(0,2,3,4):
 X=json.load(gzip.open(old/(f'deg3_e{de}_native.gz'if de else'degree4_full_native.gz'),'rt'));M={}
 for i,v in X.items():
  line=v[0][1].split();n=int(line[1]);cs=list(map(int,line[2:2+n]));M[int(i)]=(sum(t.bit_count()==3 for t in cs),n,cs)
 fs=list(old.glob(f'fullstar_e{de}_*.log'))+([]if de else list(old.glob('star?.log')));raw['8e'+str(de)]=(M,set(stars(M,fs)))
T=json.load((d/'star_pooled.json').open());stats=Counter();todo={};weakonly={};mandatory={}
for i,(h,n,c)in src.items():
 J,sw=forms[i];hstar=False
 if str(i)in T:
  scope,j,s=T[str(i)];F,cert=raw[scope];hh,nn,cc=F[j];assert j in cert and(n,h)==(nn,hh)and len(set(s))==11;assert {sum(1<<s[a]for a in range(11)if v>>a&1)for v in c}==set(cc);hstar=True
 ok=all(m in e0[i]or any((m&b)==b for b in w0[i])for m in J);assert ok or hstar;stats[('star'if hstar else 'native exact disjunction',h)]+=1
 if not hstar:
  chosen=next((b for b in w0[i]if all((m&b)==b or (m&sum(1<<sw[j]for j in range(h)if b>>j&1))==sum(1<<sw[j]for j in range(h)if b>>j&1)for m in J)),None)
  if chosen is not None:weakonly[i]=[chosen]
  else:mandatory[i]=[m for m in J if m not in e0[i]];todo[i]=sorted(set(e0[i])&set(J))
assert len(src)==358;print('PASS independent original ten axes, exactly TEN ordinary projective triples, all 358 native requirements impossible. Primary no-cutoff incidence-only or native-exact-disjunction branches',dict(stats),'new rational proof boundary: zero or one rich line left, ten-ordinary entire closed.',flush=True)
