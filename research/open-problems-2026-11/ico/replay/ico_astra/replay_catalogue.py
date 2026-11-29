"""Regenerate deterministic CNFs, independently check the stored DRAT listing, and verify all 220 triples by global action.
Use --control for exact width-12 all-geometric positive controls on the *same* reduced SAT equations."""
from near_symmetric_support import *
def replay(t=3,control=False):
 rs=orbits(t);tot=0;proof=0
 for j,(r,n) in enumerate(rs):
  h=json.loads((here/'near_catalogue'/f'w11_t{t}_o{j}.json').read_text());assert h['multiplicity']==n and h['fixed']==list(r);Nf,an,*_ =make(r);assert h['anchor']==[list(E[x])for x in an];tot+=n
  if Nf is None:assert h['status']=='excluded_fooling';continue
  N,F=Nf;s=(f'p cnf {len(N)} {len(F)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in F)).encode();assert hashlib.sha256(s).hexdigest()==h['sha256'];tmp=Path('/tmp/ico_catalogue_replay'+str(j));cn=Path(str(tmp)+'.cnf');dr=Path(str(tmp)+'.drat');cn.write_bytes(s)
  with gzip.open(here/'near_catalogue'/f'w11_t{t}_o{j}.drat.gz','rb')as a, dr.open('wb')as b:shutil.copyfileobj(a,b)
  check=sp.run(['/tmp/drat-trim',str(cn),str(dr)],capture_output=True);assert b's VERIFIED' in check.stdout;proof+=1;dr.unlink()
  if control:
   pp,anc,*_=make(r,12);n12,f12=pp;rest=set(range(12))-set(r);choices=[]
   # Every anchor has empty fixed covers and needs a new label. Existing twelve supports suffice; pick one possible label for each anchor.
   for x in anc:
    cand=sorted(k for k in rest if (1<<k)&globals()['rest'][x]);assert cand;choices+=cand[:1];rest.remove(cand[0])
   rem=sorted(rest,key=lambda k:tuple(bool(cat[k][0]>>i&1)for i in range(32)));order=choices+rem;units=[]
   for l,k in enumerate(order):
    a,b=cat[k]
    for i in range(32):units.append((n12['r',i,l]*(1 if a>>i&1 else -1),))
    for h0 in range(30):units.append((n12['c',h0,l]*(1 if b>>h0&1 else -1),))
   f12+=units;cn.write_text(f'p cnf {len(n12)} {len(f12)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in f12));tool=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical';p=sp.run([str(tool),'-q',str(cn)],capture_output=True);assert p.returncode==10
  cn.unlink()
 print('independent regenerated cases',len(rs),'all subsets',tot,'DRAT VERIFIED',proof,'all geometric controls',control,flush=True)
if __name__=='__main__':replay(int(sys.argv[1])if len(sys.argv)>1 else 3,'--control'in sys.argv)
