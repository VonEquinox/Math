'''Genuine six-dimensional outer presentation, 11 vertices in four quotient groups, full 18-target section. Tests strict polygons, multicomponent weights and fixed-pair six-cycles.'''
import gale_cyclic_control as q
from gale_quota_data import put as putQ
from gale_sign_planes import put as putH
from itertools import combinations
P,C,J=q.make(0,A=[(i,i*i)for i in range(3)],B=[(i,i*i)for i in range(6)],extra=2);assert all(c.bit_count()==4 for c in C);assert len(P)==len(C)==18;F,N=q.face_sets(P);slacks=[]
for f in F:
 a=N[f];h=q.dot(a,P[next(iter(f))]);row=[h-q.dot(a,v)for v in P];assert max(row)<=0 or min(row)>=0;slacks.append([(abs(v),0)for v in row])
putQ(slacks);putH([tuple((z,0)for z in v)for v in P]);print('b1=e1,b2=e2,b3=e3,b4=−e1−e2−e3; group masses 1/4 each. Physical target is the 3×6 paraboloid finite grid, exposed by (2i,−1,2j).')
