from polar_balanced_bipolar_cnf import h
import json,subprocess,sys
from collections import Counter
def run(P=5,phi=3,b=13):
 X=json.loads((h/f'polar_balanced_4d_slopes_p{P}r{phi}.json').read_text());C=X['masks'];m=Counter(tuple(c for i in t if(c:=C[i]).bit_count()<16)for t in X['allowed']);L=sorted(m,key=lambda x:(-len(x),x));p=subprocess.Popen(['/tmp/ico_polar_biskip'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True);s=Counter();out=[]
 for i,t in enumerate(L):
  # All >=10 groups are impossible at b=13: each sign touches >=32-direct and needs >=4 clusters (3*(10-direct)<32-direct), so any group reaches at most 9-direct opposite groups, plus <=direct extra optional vertices.
  p.stdin.write(' '.join(map(str,[len(t),b,*t]))+'\n');p.stdin.flush();o=p.stdout.readline().strip();s[o.split()[0]]+=m[t];out.append([i,list(t),m[t],o]);
  if i%40==0 or o.startswith('FOUND'):print('case',i,'of',len(L),'actual F5 directions',m[t],o,flush=True)
 p.stdin.close();p.wait();(h/f'polar_biskip_p{P}r{phi}_b{b}.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('FINAL',len(L),'families,',sum(m.values()),'physical modular slopes covered',dict(s),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
