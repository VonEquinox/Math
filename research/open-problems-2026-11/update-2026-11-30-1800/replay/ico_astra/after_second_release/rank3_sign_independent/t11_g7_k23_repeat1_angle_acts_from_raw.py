#!/usr/bin/env python3
import argparse,json
from t11_g7_k23_repeated_common_shape_fast_exact import native_rows,build
def main():
 p=argparse.ArgumentParser()
 for x in ("raw","prefix","common","pin"):p.add_argument(x)
 a=p.parse_args();A=native_rows(json.load(open(a.raw)))
 key=lambda x:(x["m"],tuple(x["repeat"]),tuple(x["T"]))
 P={key(x):x for x in map(json.loads,open(a.pin)) if x.get("status")=="open"}
 G={key(x):x for x in map(json.loads,open(a.common)) if x.get("result")=="open"}
 R=[]
 for r in map(json.loads,open(a.prefix)):
  if r.get("status")!="open":continue
  t=key(r);m,z,T=t;g=G[t];L=[i for i in range(30) if m>>i&1]
  repeat=[tuple(i for i in L if q>>i&1) for q in z]
  _,U,_,_,_=build(A,L,T,g["high"],repeat=repeat)
  M=[0]*5
  for j in g["allowed"]:
   k,f=U[j];M[k]|=1<<f
  R.append(dict(m=m,repeat=z,T=T,P=M,high=P[t]["highs"]))
 print(json.dumps(R,separators=(",",":")))
if __name__=="__main__":main()
