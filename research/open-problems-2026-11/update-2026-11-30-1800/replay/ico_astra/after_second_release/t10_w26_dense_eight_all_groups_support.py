"""Uniform Boolean necessary common signed difference for three actual paired
form lines on each of the moving true W26 atlas support charts."""
from t10_w26_physical_formula import *
p=R/'t10_dense_eight_all_groups_loose.json'
X=json.loads(p.read_text())
q=defaultdict(list)
for j,(E,Z)in enumerate(AT):q[tuple(map(tuple,E))].append((j,Z))
B32=(1<<32)-1
def pp(Z,pair):
    a,b=[B32^Z[i] for i in pair]
    return a&~b,b&~a,B32^(a|b)
def sgok(Z,P):
    u=[pp(Z,p)for p in P]
    for b,c in product((0,1),repeat=2):
        z,p,q=u[0],u[1],u[2]
        yes=z[0]|p[b]|q[c];no=z[1]|p[1-b]|q[1-c];zz=z[2]|p[2]|q[2]
        if not ((yes&no)|((yes|no)&zz)):return True
    return False
d={}
for w,E,b,J,F,A,B,small,p,c in X:
    if w!=26:continue
    m=tuple(sorted(tuple(x)for x in p))
    for j,Z in q[tuple(map(tuple,E))]:
        k=(j,m)
        d.setdefault(k,None)
        if sgok(Z,m):d[k]=True
cnt=Counter();Y=[]
cs={}
for (j,p),v in d.items():
    if j not in cs:cs[j]=len(affine(*AT[j])[0])
    m=cs[j];cnt[m,'poses']+=1
    if not v:continue
    cnt[m,'signed support compat']+=1
    Y.append((j,p))
print('true W26 three-line support front',dict(cnt),'remaining',len(Y),flush=True)
(R/'t10_w26_dense_eight_all_groups_support_survivors.json').write_text(json.dumps(Y,separators=(',',':'))+'\n')
