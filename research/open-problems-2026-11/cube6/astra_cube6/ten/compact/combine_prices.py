from codegree_prices import *
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--reuse',action='store_true',help='reuse same-turn reproducible binary price tables');args=ap.parse_args()
 d0={c:snapshots(c)for c in (8,9)};ed=list(itertools.combinations(range(7),2))
 for s in [(1,1,1),(1,1,3),(1,2,1),(1,2,2),(1,2,4),(1,1,5),(2,2,1),(2,3,1),(1,1,9)]:
  D,w,maps=solvep(s,args.reuse);a,b,v=s[0],s[1],s[2]-s[0]-s[1]
  for c,(X,T,ids,(lo,hi),bc) in d0.items():
   for i,j,M in maps:
    yy=D[((X@M.T)%3)@w][ids].astype(np.int16)-a*T[:,i]-b*T[:,j];e=ed.index(tuple(sorted((i,j))))
    if v>0:m=-((-yy)//v);lo[:,e]=np.maximum(lo[:,e],m+(lo[:,e]-m)%3)
    elif v<0:m=yy//v;hi[:,e]=np.minimum(hi[:,e],m-(m-hi[:,e])%3)
 good={c:valid(T,lo,hi)for c,(X,T,ids,(lo,hi),bc)in d0.items()}
 for weights in [(1,1),(1,1,1),(2,1),(2,1,1),(2,2,1),(3,2,1),(1,1,1,1)]:
  l,M,w,D=prepare(weights,args.reuse)
  for c,(X,T,ids,(lo,hi),bc) in d0.items():
   for i,mat in enumerate(M):good[c]&=T@l[i]>=D[((X@mat.T)%3)@w][ids]
  print('cumulative',weights,[(c,int(np.unique(d0[c][2][v]).size),int(v.sum()))for c,v in good.items()],flush=True)
 for c,(X,T,ids,_,_)in d0.items():
  print('exact surviving root IDs',c,','.join(map(str,map(int,np.unique(ids[good[c]])))),flush=True)
