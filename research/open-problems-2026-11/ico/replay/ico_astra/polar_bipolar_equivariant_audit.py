from polar_balanced_bipolar_cnf import h
import subprocess,json,sys,os
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
def main(p=5,ph=3,b=15,threads=2):
 mode=os.environ.get('ICO_BIPMODE','skip');assert mode in ('pack','skip')
 X=json.loads((h/f'polar_balanced_equivariant_p{p}r{ph}.json').read_text());R=X['orbits'];stat=Counter();out=[]
 def check(row):
  i,m,C=row;masks=[c for c in C if c.bit_count()<16];v=subprocess.run([f'/tmp/ico_polar_bi{mode}'],input=' '.join(map(str,[len(masks),b,*masks]))+'\n',text=True,capture_output=True,check=True).stdout.strip();print('equiv',p,ph,b,'projective representative',i,'orbit',m,'families',len(masks),v,flush=True);return [i,m,v]
 # long high-coverage cases in parallel with tiny quick ones
 with ThreadPoolExecutor(max_workers=threads)as ex:
  for a in ex.map(check,sorted(R,key=lambda r:-len(r[2]))):stat[a[2].split()[0]]+=a[1];out.append(a)
 assert sum(stat.values())==X['directions'];(h/f'polar_bipolar_equivariant_{mode}_p{p}r{ph}_b{b}.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('FINAL',p,ph,b,len(R),'representatives',dict(stat),flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
