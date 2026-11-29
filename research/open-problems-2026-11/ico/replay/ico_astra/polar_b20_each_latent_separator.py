"""Every stopped segment [y,X_j] of a genuine varying 4-body has, through EACH extreme X_j, an actual facet which misses the discarded mother endpoint m on the far side. Otherwise all tight facets at X_j admit its forward segment, and a small forward displacement would belong to T. Keep the multivariate interval of X_j including P_j, excluding m."""
from polar_b20_separating_faces import research
from polar_b20_separator_cnf import use
from pathlib import Path
import inspect,sys
def go(k,r,secs,orient,full,rep):
 s=inspect.getsource(research);i=s.index('  Q=sorted(opt');j=s.index(" print('uniform",i);s=s[:i]+"""  for jj in fx:
   if I[jj][-1]!=m:continue
   options={(z,p):val for (z,p),val in opt.items()if (z>>jj)&1};Q=sorted(options,key=lambda x:(x[0].bit_count()+x[1].bit_count(),*x));R=[]
   for z,p in Q:
    if any(not(zz&~z)and not(pp&~p)for zz,pp in R):continue
    R.append((z,p))
   assert R;ALL[jj]=[(z,p,*options[z,p])for z,p in R];stats[jj]=[m,len(options),len(R)];eff.append(len(R))
"""+s[j:];s=s.replace('polar_b20_sep_{k}_{r}.json','polar_b20_eachsep_{k}_{r}.json');ns={};exec(s,research.__globals__,ns);rr=ns['research'];s=inspect.getsource(use).replace('polar_b20_sep_{k}_{r}.json','polar_b20_eachsep_{k}_{r}.json').replace('polar_b20_sep_cnf_{k}_{r}_{orient}_{full}','polar_b20_eachsep_cnf_{k}_{r}_{orient}_{full}');aux={};exec(s,dict(use.__globals__,research=rr),aux);aux['use'](k,r,secs,orient,full,rep)
if __name__=='__main__':go(*map(int,sys.argv[1:6]),'--replay'in sys.argv)
