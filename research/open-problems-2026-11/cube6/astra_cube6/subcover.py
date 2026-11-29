from symsearch import *
def sub(k=20):
 c=json.loads((path/'cert-51-0.json').read_text());bs=[tuple(map(int,t)) for t in c];ind=[B.index(b) for b in bs];M=A[:,ind];m=list(c.values());y=np.full(63,k)
 r=milp(np.zeros(len(m)),bounds=Bounds(0,m),constraints=LinearConstraint(M,y,y),integrality=np.ones(len(m)),options=dict(time_limit=30))
 print(r.status,r.message)
 if r.x is not None:
  cert={s:t-int(round(x)) for (s,t),x in zip(c.items(),r.x) if t>round(x)};(path/'cert-31-0-sub.json').write_text(json.dumps(cert))
if __name__=='__main__':sub()
