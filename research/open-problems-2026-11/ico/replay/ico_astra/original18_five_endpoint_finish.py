"""At 18 with five genuine defects: no spare on-plane slot, hence all 25 natives must really be crossed by thirteen sources. For each qualified five-residual orbit and separately tested rich-slot subspace count canonical endpoints in true Q(phi) over all real projective points/pencils; never infer absence on higher-dimensional unsearched strata."""
from three_source_nearbalanced import *
from original_balanced_real import div,mul,sumq,sub
from three_source_one_triple_setup import en
from original18_four_real_slopes import compile1,add,Fr
from math import lcm
import inspect,tempfile,subprocess,time
def solve(D,f,A,I,P,Sl,ex,pl):
 R=basis(A,P,D);n=len(R[0])-4;Y=[j for j in range(30)if j not in D];K=[];P3=[];sk=0
 for u in json.loads(f.read_text()):
  H=[[tuple(map(Fr,z))for z in v]for v in u];B=ker(H);d=len(B)
  if d<=2:K.append(B)
  elif d==3:P3.append(B)
  else:sk+=1
 ds=[str(len(Y))];GS=[]
 for j in Y:
  mark=I[j];frow=[i for i in range(32)if i not in mark];g=[]
  for k in range(4,n+4):
   pv,rr=ref([P[i]+[R[i][k]]for i in mark]);v=[O]*4;assert len(pv)==3 and 4 not in pv
   for i,a in enumerate(pv):v[a]=rr[i][4]
   r=[sub(R[i][k],sumq(mul(x,y)for x,y in zip(v,P[i])))for i in range(32)];assert all(r[i]==O for i in mark);g.append([div(r[i],Sl[i][j])if i in frow else O for i in range(32)])
  GS.append(g);ds.extend([str(j),str(sum(1<<i for i in mark)),*(en(a[i])for i in frow for a in g)])
 ds.append(str(len(K)));[ds.extend([str(len(b)),*(en(z)for r in b for z in r)])for b in K];v=subprocess.run([ex[n]],text=True,capture_output=True,input=' '.join(ds),check=True).stdout if K else '';found=set();forms=[[sumq(mul(A[j][i],R[i][k])for i in range(32))for k in range(4,n+4)]for j in D]
 for l in v.splitlines():
  if not l.startswith('REAL '):continue
  j,op,inf,a,b,c,p,q=map(int,l.split()[1:]);beta=K[j][0]if len(K[j])==1 else K[j][1]if inf else[add(i,mul(z,(Fr(a,c),Fr(b,c))))for i,z in zip(*K[j])];beta=tuple(div(x,next(v for v in beta if v!=O))for x in beta)
  if all(sumq(mul(x,y)for x,y in zip(beta,w))!=O for w in forms)or op and all(any(sumq(mul(x,y)for x,y in zip(z,w))!=O for z in K[j])for w in forms):found.add((p,q,op,beta))
 plane_results=[]
 if P3:
  ds=[str(len(P3))]
  for K3 in P3:
   ds.append(str(len(Y)))
   for j,G in zip(Y,GS):
    dic={}
    for i in range(32):
     if i in I[j]:continue
     a=tuple(sumq(mul(v,c[i])for v,c in zip(b,G))for b in K3);dic[a]=dic.get(a,0)|1<<i
    den=lcm(*(t.denominator for a in dic for x in a for t in x));ds.extend([str(sum(1<<i for i in I[j])),str(len(dic))])
    for a,m in dic.items():ds.extend([str(m),*(str(int(t*den))for x in a for t in x)])
  z=subprocess.run([pl],text=True,input=' '.join(ds),capture_output=True,check=True).stdout;import re
  for l in z.splitlines():
   if l.startswith('PLANE '):
    pp=[tuple(map(int,m))for m in re.findall(r'(\d+),(\d+)',l)];plane_results.append(any(a+b<=13 for a,b in pp))
  assert len(plane_results)==len(P3)
 ans={'D':D,'subspaces':len(K),'plane':plane_results,'higher':sk,'points':[{'p':p,'q':q,'open':o,'beta':[[str(a),str(b)]for a,b in V]}for p,q,o,V in sorted(found)]};(f.parent/(f.stem.replace('_flats','_real')+'.json')).write_text(json.dumps(ans,separators=(',',':'))+'\n')
 print('direct five fail all crossed',D,'points/pencils subspaces',len(K),'distinct genuine finite points/open witnesses',Counter(x[2]for x in found),'feasible necessary planes/all',sum(plane_results),len(P3),'unsearched higher',sk,flush=True)
def main(k,step):
 A,I,P=data();Sl=prep(30)[0];src=inspect.getsource(compile1).replace('id[0]+id[1]<=14','id[0]+id[1]<=13');ns={};exec(src,compile1.__globals__,ns)
 with tempfile.TemporaryDirectory()as d:
  t=Path(d);ex={n:ns['compile1'](n,t)for n in (4,5,6)};pl=t/'plane';subprocess.run(['g++','-O3','-std=c++20','-I',h,'-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',h/'nearfull_grid_extremal_planes.cpp','-o',pl],check=True)
  cases=json.loads((h/'original18_five_defect_supports.json').read_text());d=h/'original18_five_joint'
  for D,o,g in cases[k::step]:
   f=d/('_'.join(map(str,D))+'_flats.json');t0=time.time()
   while not f.exists():
    if time.time()-t0>900:raise ValueError(('incomplete joint width',D))
    time.sleep(1)
   solve(tuple(D),f,A,I,P,Sl,ex,pl)
if __name__=='__main__':main(*map(int,sys.argv[1:3]))
