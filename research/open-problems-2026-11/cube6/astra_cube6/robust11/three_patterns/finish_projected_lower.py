"""For any fourth-order fibre, restore every raw virtual option and, on h=3..5 single-cross branches, every true negative-B orientation. Verify any detected raw 27-sheet witness directly on 64 vertices."""
from pathlib import Path
from ast import literal_eval
from itertools import combinations,product
from collections import defaultdict,Counter
import sys,gzip,subprocess,json
p=Path(__file__).resolve().parent;sd,rd,nn=sys.argv[1:4];sf=p/sd/nn;rf=p/rd/nn;full=sd=='onecross_h345'
def comp(i,t,z=()):
 if i==1:yield z+(t,);return
 for a in range(t+1):yield from comp(i-1,t-a,z+(a,))
D=[c for z in comp(7,5)if(c:=tuple(1-v for v in z))and((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[:2])==2 and min(c[2:])>=-1))]
F=(1,0,1,0,0,0,0);ea=list(combinations(range(2,7),2))
def hit(c,s):return int(sum(c[i]for i in range(6)if s>>i&1)==1)
def emit211(e,a,k):
 b=set(range(2,7))-set(ea[e]);c=tuple(1 if i==a or i in b and i!=k else -1 if i==k else 0 for i in range(7));assert hit(c,3);return c
rawN=Path(str(rf)+'-normal.in').read_text().splitlines();cap=int(rawN[0].split()[1]);ff=[l.split()for l in Path(str(sf)+'-projected-fibres.in').read_text().splitlines()];ops=defaultdict(list)
for l in Path(str(sf)+'-projected-orient.in').read_text().splitlines():
 j,rest=l.split(' ',1);ops[int(j)].append(rest)
assert set(ops)=={int(x[0])for x in ff}
if not ff:print('PASS no whole-fourth fibres; no lower call required.');quit()
if full:
 meta=[literal_eval(l)for l in Path(str(rf)+'-lowmeta.txt').read_text().splitlines()]
else:
 if rd=='h2double':rows0=[[literal_eval(l)]for l in Path(str(rf)+'-specials.txt').read_text().splitlines()]
 else:
  src=[literal_eval(l)for l in(p/rd/'rows.txt').read_text().splitlines()];rows0=[[src[int(j)]for j in l.split()]for l in Path(str(rf)+'-specials.txt').read_text().splitlines()]
def restore(i):
 if not full:yield rows0[i];return
 c,daa=meta[i];gr=Counter(daa);pp=[]
 for (e,a),m in gr.items():
  bs=sorted(set(range(2,7))-set(ea[e]));pp.append([sum(([emit211(e,a,b)]*n for b,n in zip(bs,o)),[])for o in comp(3,m)])
 for raw in product(*pp):yield ([c]if c else[])+sum(raw,[])
srcfile=Path(sys.argv[4])if len(sys.argv)>4 else (Path(str(sf)+'-pcsig.gz')if Path(str(sf)+'-pcsig.gz').exists()else Path(str(sf)+'-sig.gz'))
at={int(l[1])for l in ff};lmap={}
with gzip.open(srcfile,'rt')as f:
 for i,l in enumerate(f):
  if i in at:
   g,t,*a=l.split();lmap[i]=(int(g),[int(z)for z in a if int(z)<64])
  if len(lmap)==len(at):break
assert set(lmap)==at;ns=[];targets=[];lops=[];ext=[]
for seq,sl,g,word,*rr in ff:
 si,mark=lmap[int(sl)];assert si==int(g)and word=='raw'
 for r in map(int,rr):
  for extra in restore(r):
   Y=[11-hit(F,s)-sum(hit(c,s)for c in extra)if s not in(0,3) else 0 for s in range(64)]
   if not full:assert Y==list(map(int,rawN[r+1].split()))
   for x in mark:Y[x]+=1
   ix=len(ns);ns.append(Y);ext.append(extra);targets.append(f'{g} E {64+ix}');lops.extend(str(ix)+' '+z for z in ops[int(seq)])
Base=str(sf)+'-terminal';Path(Base+'.normal').write_text('\n'.join([f'{len(ns)} {cap}',*[' '.join(map(str,y))for y in ns]])+'\n');Path(Base+'.e').write_text('\n'.join(targets)+'\n');Path(Base+'.op').write_text('\n'.join(lops)+'\n')
with open(Base+'.log','w')as o:subprocess.run([str(p/'crosscut_low'),Base+'.e',Base+'.normal',Base+'.op',Base+'.true'],stdout=o,check=True)
for l in Path(Base+'.true').read_text().splitlines():
 ix,word,*co=l.split();assert word=='native';R=[F,*ext[int(ix)]]
 for z in co:j,t=map(int,z.split(':'));R+=[D[j]]*t
 N=[sum(hit(c,s)for c in R)for s in range(64)];assert len(R)==27 and N[0]==0 and min(N[s]for s in range(64)if s not in(0,3))>=11 and 2<=N[3]<=5
 (p/'FREE-PAIR-27-VERIFIED.json').write_text(json.dumps(dict(rows=R,native=N,source=[sd,rd,nn,int(ix)])));print('TRUE native 27-plane free q witness with h',N[3],'histogram',Counter(N),flush=True);break
print('RESTORED',len(ff),'high-only bundles to',len(ns),'native signed targets /',len(lops),'quartic options;',Path(Base+'.log').read_text().splitlines()[-1])
