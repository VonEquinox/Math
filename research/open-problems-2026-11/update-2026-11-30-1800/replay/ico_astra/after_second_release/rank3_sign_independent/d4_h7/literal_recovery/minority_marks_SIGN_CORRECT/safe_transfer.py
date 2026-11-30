from pathlib import Path
import hashlib,json,re,collections,itertools,sys
P=Path('.')
C=(P/'side2_true_canon.dat').read_text().splitlines()
J=(P/'../i6_canon_byid.txt').read_text().splitlines()
Old=(P/'../minority_marks/i6side2_new_maximal.txt').read_text().splitlines()
O=set()
for f in (P/'../minority_marks').glob('side2_cert_*log'):
 for g in f.read_text().splitlines():
  if re.fullmatch(r'\d+ \d+ \d+ \d+ \d+ [a-f0-9]{64} VERIFIED',g):
   O.add(int(g.split()[0]))
assert len(O)==1287
def parse(x):
 n,*a=map(int,x.split());assert n==len(a) and a==sorted(set(a));return tuple(a)
def bits(a):return sum(1<<x for x in a)
S=[(0,i,parse(J[i]))for i in range(6500)]+[(1,i,parse(Old[i]))for i in sorted(O)]
X=[bits(a)for t,i,a in S];rev=collections.defaultdict(list)
for i,(t,j,x)in enumerate(S):
 for a in x:rev[a].append(i)
def identity(a):
 m=bits(a);i=min(a,key=lambda z:len(rev[z]))
 return next((j for j in rev[i]if m&~X[j]==0),None)
F=[];D={};T={}
for i,s in enumerate(C):
 a=parse(s);k=identity(a)
 if k is None:F.append((i,a,bits(a)))
 else:D[i]=S[k][:2]
# Optionally use exact raw marker-preserving permutation on the known family.
# Initial report uses direct canonical inclusion only.
B=[];R=collections.defaultdict(list);M={}
for i,a,b in sorted(F,key=lambda x:(-len(x[1]),x[1])):
 x=min(a,key=lambda s:len(R[s]))
 j=next((k for k in R[x]if b&~B[k][2]==0),None)
 if j is None:
  j=len(B);B.append((i,a,b))
  for z in a:R[z].append(j)
 M[i]=j
s=''.join(' '.join(map(str,[len(a),*a]))+'\n'for i,a,m in B)
Path('true_side2_reduced.dat').write_text(s)
Path('true_side2_reduction_proof.json').write_text(json.dumps({'known_transfer':D,'new_refs':M,'new_maxima':[i for i,a,m in B]},separators=(',',':')))
print('true real side2 literal',len(C),'canonical',len(set(C)),'transfer exact sign-independent',collections.Counter(i for i,j in D.values()),'open literal',len(F),'inclusion-maximal new',len(B),hashlib.sha256(s.encode()).hexdigest(),flush=True)
