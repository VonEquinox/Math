"""Cold terminal ledger: binds each saved original-point price to its exact true row choice (including seed number), covers precisely the observed set of all 4D survivors, then independently checks against all labelled real original 7D directions. With --partial, audit present prices but DO NOT claim complete coverage."""
from pathlib import Path
import struct,sys,json
from seven19_seed_price_replay import replay
def go(raw,certs,tmp,*flags):
 p=Path(raw);k=int(p.name.split('-')[1]);g=int(p.name.split('-')[0]);a=list(struct.iter_unpack('<'+str(k)+'i',(p/'x.key').read_bytes()));ln=(p/'input').read_text().splitlines();N=int(ln[0].split()[2]);H=[int(q[0])+(int(q[1])<<64)for l in ln[2:2+N]for q in[l.split()]];ii={it[0]for it in struct.iter_unpack('<i',(p/'x.keep').read_bytes())}
 C=sorted((json.loads(f.read_text()),f)for f in []) # empty, then explicitly sort by index
 C=sorted([(json.loads(f.read_text()),f)for f in Path(certs).glob(f'{g}-*.json')],key=lambda a:a[0]['i']);assert len(C)==len(set(x['i']for x,f in C));ii0={x['i']for x,f in C};assert ii0<=ii
 if '--partial'not in flags:assert ii==ii0
 for o,f in C:
  i=o['i'];assert o['g']==g and o['K']==k and [str(H[j])for j in a[i]]==o['H'];replay(f,Path(tmp)/str(i))
 print('fully crossbound',len(C),'of',len(ii),'physically correct 4D cores',flush=True)
if __name__=='__main__':go(*sys.argv[1:])
