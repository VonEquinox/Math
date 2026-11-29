"""For the three independent signed mixed classes, a true raw height is in each of three pairwise sums H_Di+H_Dj (two nonparallel source directions span the actual residual plane). Enforce their entire intersection on ALL three twin pairs and every outside label. Fully rational-algebraic positive cone and complete target-induced face family; no specific actual source symmetry."""
import inspect
from polar_2L3_five_hierarchy import *
import polar_r2_3line_tree_physical as x
from polar_r2_3line_common_residual import null,faces
from polar_2L3_joint_stress import rb
from itertools import combinations
from functools import lru_cache
cfg={}
@lru_cache(None)
def common(K,pr):
 Ds=[tuple(j for j in K if not(t>>j&1))for t in pr[2:5]];I=tuple(z for a,b in combinations(Ds,2)for z in ker(null(a)+null(b)));C=rb(ker(I))if I else tuple(tuple(one if i==j else O for i in range(30))for j in range(30));assert len(C)>=9;return C
@lru_cache(None)
def globalcat(C):
 B=list(zip(*C));R=JDD(set(map(tuple,B)),len(C));M=[]
 for v in R:
  a=[qdot(b,v)for b in B];assert all(sign(z)>=0 for z in a);M.append(masks(a))
 M=list(set(M));Y=tuple(faces(M));print('triple transverse intersection dimension',len(C),'rays',len(M),'positive ext rectangles',len(Y),flush=True);return Y
@lru_cache(None)
def rr_source(D):
 I=tuple(ker(null(D)))+tuple(ker(cfg['C']));B=ker(I);V=list(zip(*B));R=JDD(set(r for r in map(tuple,V)if any(x!=O for x in r)),len(B));ms=[]
 for v in R:
  a=[qdot(row,v)for row in V];assert all(sign(z)>=0 for z in a);ms.append(masks(a))
 return ms
# Prune the geometric two-sheet cone with additional annihilators before doing the independent true sheet face split.
src=inspect.getsource(x.sheets).replace('@lru_cache(None)','').replace('B=ker([[row[i]for i in js]for k,row in enumerate(Bal)if k in keep]);','B=ker([[row[i]for i in js]for k,row in enumerate(Bal)if k in keep]+[[row[i]for i in js]for row in ker(cfg[\'C\'])]);');orig=dict(vars(x));orig.update(globals());exec(src,orig);sh0=orig['sheets']
origl=dict(vars(z))if hasattr(z,'__dict__')else dict(globals());origl.update(globals());origl.update(old=sh0,rr=rr_source);s0=inspect.getsource(loose).replace('@lru_cache(None)','');exec(s0,origl);sh=origl['loose']
# A direct apex can be tested by a row+column union relaxation without positive rank-one assumptions.
rr0=dict(globals());rr0['outrect']=lambda K:globalcat(cfg['C']);exec(inspect.getsource(verify_node),rr0);vn=rr0['verify_node'];e=dict(vars(a));e.update(sheets=sh,verify_node=vn);src=inspect.getsource(a.go);s=src.index('states={(possible,real)}');exec(src[:s]+'''return verify_node(opt,LB,E,K,real,possible,q)\n''',e)
if __name__=='__main__':
 ix=int(sys.argv[1]);K,_,_,_,ps=json.loads((h/'polar_r2_2l3_SSS_5.json').read_text())[ix];K=tuple(K);out=[]
 for p,n in ps:
  pr=tuple(sum(1<<j for i,j in enumerate(K)if l>>i&1)for l in p);cfg['C']=common(K,pr);rr_source.cache_clear();print('BEGIN',K,p,'common linear source dim',len(cfg['C']),flush=True);s,v=e['go'](K,tuple(p),'SSS');out.append([K,p,n,dict(s),v]);print('RESULT',K,p,dict(s),'open',len(v),flush=True);(h/f'polar_2L3_five_common_{ix}.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
