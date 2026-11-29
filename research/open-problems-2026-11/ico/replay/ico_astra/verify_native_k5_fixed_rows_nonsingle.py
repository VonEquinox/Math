"""Every one of ten fixed rows in a putative width11 K5 model genuinely receives at least two different factor profiles. Projection from an exclusive fixed row to a primitive Gamma source ray is not itself assumed to be forbidden: instead a concrete 22x20 companion survives after erasing that row and one hinge shore."""
from pathlib import Path
from residual_screen import *
from refined_cnf import encode
from itertools import combinations
import os,subprocess,tempfile,gzip,shutil,csv,json,hashlib
p=Path(__file__).resolve().parent;t=p/'nativeGraph';src=json.load((t/'forced233699955_1.json').open());S=[[tuple(z)for z in r]for r in src['S']];P=json.load((t/'K5rank4_poly.json').open());H=P['axes'];J=src['columns'];V=set(i for i,_,_,_ in P['hinge_rows']);fixed=[r for r in P['Xrows']if r not in V];u=fixed[0];M=src['m'];norm=lambda r:tuple(div(x,next(v for v in r if v!=O))for x in r);W=list(map(norm,S));trans=set()
for l in(p/'eleven_native/H3target.dat').open():
 g=list(map(int,l.split()));ids={j for j in range(30)if M>>j&1}
 if {g[j]for j in ids}!=ids:continue
 q=[J.index(g[j])for j in J];pr=[W.index(norm([r[k]for k in q]))for r in S];assert sorted(pr)==list(range(24));trans.add(pr[u])
assert trans==set(fixed);sups=[{i for i,a in enumerate(r)if a!=O}for r in S];assert all(not sups[v]<=sups[w]for v in fixed for w in range(24)if w!=v)
shore=1;h=H[shore];cols=[j for j in range(30)if S[h][j]==O];rows=[i for i in range(24)if i!=u and any(S[i][j]!=O for j in cols)];Z=[[S[i][j]for j in cols]for i in rows];assert len(Z)==22 and len(cols)==20 and matrix_rank(Z)==4;anc=[(20,16),(17,4),(15,3),(13,10),(12,8),(2,11)];assert all(Z[i][j]!=O for i,j in anc)and all(Z[i][l]==O or Z[k][j]==O for(i,j),(k,l)in combinations(anc,2))
with tempfile.TemporaryDirectory(prefix='r4fixedcold')as d:
 d=Path(d);cn=d/'f';pr=d/'proof';dt=d/'drat';encode(Z,9,cn,anc,True,True,False);assert hashlib.sha256(cn.read_bytes()).hexdigest()=='3e8cea615c93894963c39ff5f957c9f813055d868fe64516f0909438414a2ea5'
 with gzip.open(t/'K5singleFace1.gz','rb')as a,pr.open('wb')as b:shutil.copyfileobj(a,b)
 subprocess.run(['cc','-O2',p.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',dt],check=True);a=subprocess.run([dt,cn,pr],capture_output=True,text=True,check=True);assert 's VERIFIED'in a.stdout
print('PASS every one of ten mandatory fixed rows requires >=2 actual suppliers out of the nine residual labels: its support cannot fit ANY other native row, so if singly generated the label dies on erasing that row and another dies on restricting to the 20-point zero shore of one hinge; the remaining native 22x20 already has rank+ >=10 by cold DRAT.',flush=True)
