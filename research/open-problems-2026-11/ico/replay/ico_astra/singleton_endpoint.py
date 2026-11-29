"""All vertex-side rank-two C cases with *at least* one singleton missing endpoint class, canonicalized by actual axes, not support symmetry."""
from midpoint_orbit_cases import *
from moment_balance import augment
def run2(side,idx,secs,proof=False):
 base=f'/tmp/ico_even{side}_2.cnf';src=f'/tmp/ico_mom{side}2.cnf';P=[road,vc][side];n=62*11+len(E)*11;c=lambda i,s:n+1+2*i+s;t=lambda l,s:n+1+2*len(P)+2*l+s
 per=perm_axes(P,side);U=set((i,j)for i in range(len(P))for j in range(len(P))if i!=j);cases=[]
 while U:
  a,b=min(U);o={(g[a],g[b])for g in per};U-=o;cases.append((a,b,len(o)))
 h,q,ss=cases[idx];path=f'/tmp/ico_sing{side}_{idx}.cnf';pf=path+'.drat';dest=here/'midpoint_cases';k=f'single_{side}_{idx}';ZZ=[(c(h,0),),(c(q,1),)]+[(-c(i,0),)for i in range(len(P))if i!=h]
 # At least one factor misses >=2 vertex axes; with one singleton endpoint class, the other must contain a second axis.
 if side==1:ZZ.append(tuple(c(i,1)for i in range(len(P))if i!=q))
 head,f=Path(src).read_bytes().split(b'\n',1);xx,y=map(int,head.split()[2:]);raw=f'p cnf {xx} {y+len(ZZ)}\n'.encode()+f+b''.join((' '.join(map(str,v))+' 0\n').encode()for v in ZZ);Path(path).write_bytes(raw);tool=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';proc=sp.run([str(tool),'--modelalllits','-t',str(secs),path]+([pf]if proof else []),capture_output=True);ans={'case':[h,q,ss],'seedhash':hashlib.sha256(raw).hexdigest(),'status':str(proc.returncode)}
 if proc.returncode==20 and proof:
  v=sp.run(['/tmp/drat-trim',path,pf],capture_output=True);assert b's VERIFIED'in v.stdout;(dest/(k+'.verify')).write_bytes(v.stdout);ans['verified']=True
  with open(pf,'rb')as a,gzip.open(dest/(k+'.drat.gz'),'wb',compresslevel=6)as b:shutil.copyfileobj(a,b)
 (dest/(k+'.json')).write_text(json.dumps(ans)+'\n');Path(path).unlink(missing_ok=True);Path(pf).unlink(missing_ok=True);print('singleton endpoint',side,idx,ans,flush=True)
if __name__=='__main__':run2(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),'--proof'in sys.argv)
