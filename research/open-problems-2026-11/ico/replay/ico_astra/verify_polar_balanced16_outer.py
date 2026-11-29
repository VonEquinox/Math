"""One-command exact audit. Baseline finite-field search certificate tables and 25 actual surviving cut directions (15+10 after removing one-vs-five). Optional --fresh recomputes the 304 independent Boolean DRATs instead of relying only on the independent skip recursion. Accept only case-specific conclusions after checked certificates."""
from verify_polar_rankone_six import run,h
from polar_w16_targets import *
from polar_balanced_cut_graph import data,graph
import gzip,hashlib,tempfile,sys
sha={2:'30200a5d06e8959d6d09f5a94b53cd41998cbfe80c53a823582c1e20c4b5efc6',3:'0be761e3d7c0adc61a3baf7b11c6ff2115817fd0f17be4ef8e4ecf7341c597c7',4:'ac3fd70c014d21af5b13c755cbf94909d82936d6b8c825af14badda5441f84f7',5:'b9260805fd8b704a1546b080012a5856b8fb593693a17b74dc3b552356c41a49'}
anc={2:[(18,5),(24,14),(0,6),(1,15),(29,4),(20,0),(28,12),(14,2)],3:[(28,1),(22,6),(24,3),(12,11),(21,13),(10,4),(3,9),(23,7)],4:[(23,2),(16,0),(15,5),(11,3),(7,10),(9,12),(13,4),(0,11)],5:[(28,1),(22,6),(24,3),(29,13),(12,11),(10,4),(3,9),(23,7)]}
def check(k):
 if k in (2,3):B=target16(k)
 else:
  from polar_w16_extra import get
  B=get(k)
 A=anc[k];assert all(B[i][j]!=O for i,j in A)and all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(A,2))
 if k==2:
  fr=[{j for j,x in enumerate(z)if x==O}for z in B];assert len(fr)==32 and all(set.intersection(*(rr for rr in fr if j in rr))=={j}for j in range(16))
 with tempfile.TemporaryDirectory(prefix='ico_v16_')as d:
  t=Path(d);cn=t/'c';p=t/'p';encode(B,11,cn,A,True,True,False);assert hashlib.sha256(cn.read_bytes()).hexdigest()==sha[k];p.write_bytes(gzip.decompress((h/f'polar_balanced16_c{k}_refined.drat.gz').read_bytes()));a=run(['/tmp/ico_drattrim',cn,p],capture_output=True,text=True).stdout;assert 's VERIFIED'in a;print(a[a.index('c detected empty'):].strip(),flush=True)
 print('PASS independently regenerated all exact rows, CNF and checked DRAT for endpoint case',k,flush=True)
def main():
 import os;os.chdir(h)
 A,U,L=data()
 for k in (1,2,3):graph(tuple(range(k)),A,U,L)
 # independent brute through each subset, no DFS bound or assumptions on which graph degrees are special
 for k in (2,3):
  x=json.loads((h/f'polar_cutgraph_{k}.json').read_text());E=x['edges'];N=len(x['heights']);allz=[];I=[sum(1<<j for j,e in enumerate(E)if i in e)for i in range(N)];uu=[0]
  for t in range(1,1<<N):uu.append(uu[t&(t-1)]|I[(t&-t).bit_length()-1])
  for t in range(1<<N):
   if N-t.bit_count()+uu[t].bit_count()<=16:allz.append(t)
  assert sorted(allz)==([0]if k==2 else[0,x['omitted'][0]]) and len(E)==32 and len(set(map(tuple,E)))==32
 run([sys.executable,'polar_balanced16_directions.py'])
 if '--fresh'in sys.argv:run([sys.executable,'polar_b16_direction_sat.py','4'])
 ids=[int(v)for v in sys.argv[1:]if v.isdigit()]or[2,3]
 for k in ids:check(k)
 if 2 in ids and (3 in ids or {4,5}<=set(ids)):print('PASS common 4D balanced slice has AT LEAST SEVENTEEN vertices if polar admits a bounded eleven-vertex six-dimensional outer of total residual rank TWO. Not the unrestricted xc.',flush=True)
if __name__=='__main__':main()
