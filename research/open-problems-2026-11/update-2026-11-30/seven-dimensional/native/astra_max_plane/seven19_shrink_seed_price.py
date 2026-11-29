from pathlib import Path
import json,sys,numpy as np,math
def go(z,cert,new):
 z=Path(z);t=json.loads((z/'spec.json').read_text());w=np.array(json.loads((z/'int.json').read_text())['y']);C=json.loads(Path(cert).read_text());D=np.array(t['D']);L=t['L'];Y=np.fromfile(z/'raw','u1').reshape(-1,len(D))
 for n in range(1,500):
  y=np.maximum(0,np.rint(n*w/w.max())).astype('i4');v=Y@y;M=int(max(v));p=int(D@y);gap=p-L*M
  if gap>0:
   print('small certificate',n,'nonzero',sum(y>0),'demand',p,'cap',M,'gap',gap,y.tolist(),flush=True)
   out=[0]*127
   for b,j in zip(t['ob'],y):
    for s in b:out[s-1]=int(j)
   C['y']=out;Path(new).write_text(json.dumps(C,separators=(',',':')));return
if __name__=='__main__':go(*sys.argv[1:])
