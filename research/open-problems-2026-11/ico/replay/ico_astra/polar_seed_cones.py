from polar_value_capacity import pre
from polar_dd_audit import S
from refined_cnf import O
from pathlib import Path
def main():
 with open('/tmp/ico_polar3_cones.dat','w')as f:
  print(3,file=f)
  for D in ([],[0,2,8],[0,2,18]):
   sz,T,r,V=pre(D);print(sum(1<<j for j in D),len(r),*r,file=f)
  print(*(sum(1<<i for i in range(30)if S[i][j]==O)for j in range(32)),file=f)
 p=Path('/tmp/ico_polar3_angular.dat').read_text().splitlines();h=int(p[2])+3;n=int(p[h]);k=h+1;out=[]
 for a in range(n):
  s=p[k].split();ns=int(s[1]);ng=int(s[2+ns]);e=k+ng+2
  if not s[0].endswith('D0_2_4'):out.append(p[k:e])
  k=e
 assert k==len(p)and len(out)==48
 Path('/tmp/ico_polar3_sameonly.dat').write_text('\n'.join(p[:h]+[str(len(out))]+[x for v in out for x in v])+'\n')
if __name__=='__main__':main()
