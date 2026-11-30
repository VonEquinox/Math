import pathlib,json,collections,sys
P=pathlib.Path('/tmp')
directory=P/'root_m7_N33_johnson'
atlas={a['id']:a['C']for a in json.load(open(P/'root_right_m7_atlas_prefilter.json'))}
target=int(sys.argv[1]) if len(sys.argv)>1 else 6000
run=sys.argv[2] if len(sys.argv)>2 else 'a'
threads=int(sys.argv[3]) if len(sys.argv)>3 else 2
I={}
seen=collections.Counter()
for l in (P/'root_right_m7_support_iso.out').read_text().splitlines():
 if len(s:=list(map(int,l.split())))not in (4,15):continue
 i,d,j,e=s[:4]
 assert (i,d)not in I and 0<=e<33
 I[(i,d)]=(j,e)
 if len(s)==15:
  p=s[4:];assert sorted(p)==list(range(11))
  assert {sum(1<<p[t]for t in range(11)if c>>t&1)for k,c in enumerate(atlas[i])if k!=d}==set(atlas[j][:e]+atlas[j][e+1:])
 else:assert (i,d)==(j,e)
 seen['alias' if len(s)==15 else 'new']+=1
assert len(I)==108075
assert all(I[x]==x for x in I.values())
known={}
partial={}
for f in directory.glob('split[0-9]'):
 for l in f.read_text().splitlines():
  z=l.split()
  if len(z)<5:continue
  i=int(z[0])
  if z[1]=='S':continue
  bad={int(x)for x in z[5:]}
  assert len(bad)+int(z[3])==33
  partial[i]=bad
  for d in range(33):
   if d not in bad:known[I[i,d]]='X'
for p in directory.glob('modeout*'):
 for l in p.read_text().splitlines():
  a=l.split()
  if len(a)==5 and a[2] in ('X','S'):known[I[int(a[0]),int(a[1])]]=a[2]
R=collections.defaultdict(set)
for (i,d),k in I.items():
 if known.get(k)!='X':R[i].add(k)
L=[];queued=set()
for f in directory.glob('modein*'):
 for raw in f.read_text().splitlines()[1:]:
  t=raw.split()
  if len(t)==34:queued.add(I[int(t[0]),int(t[1])])
for i,n in sorted(R.items(),key=lambda t:(len(t[1]),t[0])):
 for k in sorted(n):
  if k not in queued and k not in known:L.append(k);queued.add(k)
 # Keep immediately near terminal charts first, then one representative per cross-chart class.
 if len(L)>=target:break
print('mapping',seen,'verified modes',len(known),'full terminal charts',3275-len(R),'remaining partial charts with ≤5 modes',sum(len(x)<=5 for x in R.values()))
for idx in range(threads):
 out=directory/('modein_'+run+'_'+str(idx))
 with out.open('w') as f:
  f.write((directory/'in0').read_text().splitlines()[0]+'\n')
  for i,d in L[idx::threads]:
   c=atlas[i];print(i,d,*(c[:d]+c[d+1:]),file=f)
with (directory/'transferpartial.json').open('w')as f:json.dump({'pendingCount':{i:len(r)for i,r in R.items()},'provedIds':sorted(set(i for i,d in I)-set(R)),'knownModes':len(known)},f)
