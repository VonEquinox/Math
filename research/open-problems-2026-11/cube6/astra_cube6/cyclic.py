from symsearch import *
g=cyc(*[tuple(range(7))]);M,os,oc=sysbuild([g]);c=np.array([len(o) for o in oc])
def hunt(k,n):
 t=time.monotonic();sys=np.vstack((M,c));ly=[k]*len(os)+[n];uy=[np.inf]*len(os)+[n]
 res=milp(np.zeros(len(oc)),bounds=Bounds(0,np.full(len(oc),n//7)),integrality=np.ones(len(oc)),constraints=LinearConstraint(csc_matrix(sys),ly,uy),options=dict(time_limit=30))
 if res.x is not None:
  cert={''.join(map(str,B[j])):int(round(q)) for q,col in zip(res.x,oc) if round(q) for j in col};(path/f'cover-{k}-{n}-cyclic.json').write_text(json.dumps(cert))
  print('FOUND',k,n,[(B[o[0]],round(x)) for o,x in zip(oc,res.x) if round(x)],flush=True)
 else:print('NOTFOUND',k,n,res.message,time.monotonic()-t,flush=True)
if __name__=='__main__':
 hunt(11,28);hunt(20,49);hunt(31,77)
