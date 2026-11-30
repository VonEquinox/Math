import json,itertools,collections
G=json.load(open('/tmp/root_right_m7_atlas_prefilter.json'));old=json.load(open('/tmp/root_m7_double_sieve.json'));R=set(old['ruled']);out={};cases=collections.Counter()
for u in G:
 i=u['id']
 if i in R:continue
 C=u['C'];N=len(C);e=N-32;D=u['R']['D'];v=u['R']['v'];a=0
 bank=[]
 for d,t in zip(D,v):
  bank+= [L for L in [list(range(a,a+t)),list(range(a+t,a+d))]if len(L)>=2]
  a+=d
 found=None
 for n in (3,4):
  for tab in itertools.combinations(bank,n):
   base=sum(1<<k[0]for k in tab);q=sum(c&base==base for c in C);st=tuple(sorted(map(len,tab)))
   reasons=[]
   if n==3 and q>e+1:reasons.append('same-center-triple-cube-cap1')
   if n==3 and st==(2,2,3) and q>e:reasons.append('no-full-3x2x2')
   if n==4 and q>e:reasons.append('no-full-2^4')
   # A chart with >=3 label bank chooses any tested two labels in that bank.
   if reasons:
    found=[list(map(list,tab)),q,e,reasons];break
  if found:break
 if found:
  out[str(i)]=found
  for x in found[-1]:cases[x]+=1
print('input',len(G)-len(R),'reject',len(out),'reasons',dict(cases),'remain',len(G)-len(R)-len(out))
json.dump(out,open('/tmp/root_right_m7_next_grid_sieve.json','w'))
