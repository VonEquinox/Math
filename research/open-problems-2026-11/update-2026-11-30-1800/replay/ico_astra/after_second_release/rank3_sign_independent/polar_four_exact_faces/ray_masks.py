import json,sys,subprocess
from pathlib import Path
from polar_capacity_census import reps
from polar_dd_audit import equations, H,A,I
O=Path(sys.argv[1]); out=[]
for D,cnt in reps(4):
 B=equations(D,H,A,I)
 f=' '.join(map(str,[len(B),*(x for r in B for x in r)]))+'\n'
 s=subprocess.run(['/tmp/euler_polar_native_gamma_dd'],input=f,text=True,capture_output=True,check=True).stdout
 N,dim,vars,*mask=map(int,s.split());assert N==len(set(mask)) and all(0<m<2**30 for m in mask)
 out.append({'D':D,'count':cnt,'mask':mask,'N':N,'d0':dim,'x':vars});print(D,cnt,N,dim,vars,flush=True)
O.write_text(json.dumps(out,separators=(',',':'))+'\n')
