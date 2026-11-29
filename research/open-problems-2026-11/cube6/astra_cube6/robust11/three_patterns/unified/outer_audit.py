"""Canonicalize all exceptional rows and singleton marks together, in the reverse ordering to catalog.py. Compare each exact shape projection using all seven row multiplicities directly."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement as cw
from collections import Counter
import subprocess,json
p=Path(__file__).resolve().parent;V=[s for s in range(128)if 1<=s.bit_count()<=3];G=[a+b for a in permutations(range(2))for b in permutations(range(2,7))];z={};geo={};li={s:i for i,s in enumerate(V)}
for line in (p.parent.parents[2]/'astra_clifton4/real_orbits6.tsv').open():
 d,*x,mask=map(int,line.split());z[d,tuple(sorted(x+[2*d-sum(x)]))]=None
assert len(z)==243
def native(c,d):return tuple(int(sum(c[i]for i in range(7)if s>>i&1)==d)for s in V)
R=[];I=[];loss=[];rid={}
for d,c in z:
 bits=native(c,d);L=60-sum(x*(0,10,2,1)[s.bit_count()]for s,x in zip(V,bits));assert L==0 or L>=12
 if L<=0 or L>25:continue
 for cc in set(permutations(c)):rid[d,cc]=len(R);R.append((d,cc));I.append(native(cc,d));loss.append(L)
assert len(R)==7350 and 13 not in loss
# Physical pass over all eligible multiset configurations. Form combined orbit FIRST.
rgs=[[rid[d,tuple(c[j]for j in g)]for d,c in R]for g in G];sgs=[[g.index(j)for j in range(7)]for g in G];minunit=min(loss)
short=[i for i,l in enumerate(loss)if l==12 and not I[i][li[3]]];reg=[()]+[(i,)for i in range(len(R))]+list(cw(short,2));Q={};T={};labels=Counter();orbs=Counter()
def witnesskey(r,s,gi):return tuple(sorted(rgs[gi][i]for i in r)),tuple(sorted(sgs[gi][j]for j in s))
for h in range(13):
 seen=set();T[h]={}
 for r in reg:
  ll=sum(loss[i]for i in r);rem=25-2*h-ll
  if rem<0 or sum(I[i][li[3]]for i in r)>h:continue
  for A in range(rem//10+1):
   for ss in cw(range(7),A):
    if (r,ss)in seen:continue
    fam={witnesskey(r,ss,i)for i in range(240)};assert not fam&seen;seen.update(fam);key=min(fam);orbs[h]+=1
    inc=[sum(I[j][i]for j in r)for i in range(63)];h0=inc[li[3]];za=sum(x for x,s in zip(inc,V)if s.bit_count()==1);pa=sum(x for x,s in zip(inc,V)if s.bit_count()==2);ta=sum(x for x,s in zip(inc,V)if s.bit_count()==3);ga=sum(inc[li[3|1<<j]]-inc[li[1<<j]]for j in range(2,7))
    q=(27-len(r),77+A-za,220+h-pa,385-ta,3*(h-h0)+sum(i>=2 for i in ss)+ga,rem-10*A);T[h][key]=(q,len(fam));Q[q]=None
 labels[h]=len(seen)
qv=sorted(Q);(p/'outer-query.in').write_text(''.join(' '.join(map(str,q))+'\n'for q in qv));subprocess.run([str(p/'shape_audit'),str(p/'outer-query.in'),str(p/'outer-query.out')],check=True)
with (p/'outer-query.out').open()as f:
 for ix,q in enumerate(qv):
  k,n=map(int,f.readline().split());assert k==ix;Q[q]={tuple(map(int,f.readline().split()))for j in range(n)};assert len(Q[q])==n
 assert not f.read().strip()
for h in range(13):
 observed={}
 for k,cfg in json.loads((p/f'h{h}'/'cases.json').read_text()).items():
  r=tuple(sorted(rid[d,tuple(a)]for d,a in cfg['nonunit']));s=tuple(cfg['singletons']);key=min(witnesskey(r,s,i)for i in range(240));assert key not in observed;observed[key]=(set(map(tuple,cfg['folds'])),cfg['orbit'])
 expected={k:(Q[q],m)for k,(q,m)in T[h].items()if Q[q]};assert expected==observed,(h,len(expected),len(observed));print('PASS',h,'full labelled exceptional/singleton family mass',labels[h],'marked orbits',orbs[h],'afford at least one genuine raw-single/pair/triple numeric quota',len(expected),'input high profiles',sum(len(v[0])for v in observed.values()),flush=True)
print('PASS 13 of 13. Full original three-layer multiplicities agree exactly, including dropped exceptional marks and all permitted 5/41/32/221 projections.')
