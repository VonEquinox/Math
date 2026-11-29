from polar_b17_truncated import *
from polar_balanced_cut_graph import div
from functools import reduce
def main():
 X,B,F,bs,br=br_build(True);z={}
 for q,v in br.items():
  if not({-1,1}<=set(map(sign,v))):continue
  a=next(x for x in v if x!=O);r=tuple(div(x,a)for x in v);z.setdefault(r,[]).append(q)
 Z=sorted(z,key=lambda v:tuple(tuple(map(str,x))for x in v));print('changing true bracket forms',len(z),'brackets',sum(map(len,z.values())),'number of coefficients',dict(Counter(sum(x!=O for x in v)for v in z)),flush=True)
 for f in Z[:30]:print(f,len(z[f]),z[f][0],flush=True)
 (h/'polar_b17_apexforms.json').write_text(json.dumps([[[[str(a),str(b)]for a,b in r],z[r]]for r in Z],separators=(',',':'))+'\n')
if __name__=='__main__':main()
