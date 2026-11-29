from nine_seven_physical import *
import inspect
import nine_seven_physical as v
def pending(k):
 s=inspect.getsource(v.tally);a=s.index(" print('source-wise");ns={};exec(s[:a]+" return unresolved,R,N,H,st\n",v.__dict__,ns);return ns['tally'](k)
if __name__=='__main__':
 import argparse
 for k in (4,7):
  L,R,N,H,S=pending(k);print('PENDING ',k,len(L),Counter(H[i]for i in L),'branches',sum(len(R[i])for i in L));(O/f'pending{k}.json').write_text(json.dumps({i:sorted(R[i])for i in L}))
