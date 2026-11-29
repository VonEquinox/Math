'''Exact signs of every ordered affine hyperplane spanned by three true target vertices for alternating positive convex-hull/radon tests.'''
from gale_chords import vs,fs,F,div,O,sign
from construct_ico import diff,cross,dot,mul,sub
from gale_cyclic_control import face_sets
from itertools import combinations
from pathlib import Path

def put(W):
 n=len(W);K=set()
 for a,b,c in combinations(W,3):
  g=cross(diff(b,a),diff(c,a));assert any(v!=O for v in g);ss=[sign(dot(g,diff(x,a)))for x in W];p=sum(1<<i for i,t in enumerate(ss)if t>0);m=sum(1<<i for i,t in enumerate(ss)if t<0);K.add((p,m));K.add((m,p))
 Path(f'/tmp/ico_signplanes{n}.dat').write_text(f'{n} {len(K)}\n'+''.join(f'{a} {b}\n'for a,b in sorted(K)));print('exact signed hyperplane masks',n,len(K),flush=True)

def ctrl(k):
 import gale_cyclic_control as c
 if k==0:A=[(i,i*i)for i in range(-2,3)];B=A
 else:A=[(i,i*i if not(0<=i<k)else 30-i*i)for i in range(-3,4)];B=[(-1,1),(0,0),(1,1)]
 W=[(x,y+v,z)for x,y in A for z,v in B];F,N=face_sets(W);ext=[]
 for i in range(len(W)):
  ns=[N[f]for f in F if i in f]
  if any(c.dot(c.cross(a,b),d)for a,b,d in combinations(ns,3)):ext.append(i)
 return [tuple((z,0)for z in W[i])for i in ext]
if __name__=='__main__':
 put(vs);put([tuple(div(x,F[f][1])for x in F[f][0])for f in fs]);
 for k in range(3):put(ctrl(k))
