from symsearch import *
def fmt(g):
 cyc=[];s=set()
 for i in range(7):
  if i in s:continue
  c=[];j=i
  while j not in s:c.append(j);s.add(j);j=g[j]
  if len(c)>1:cyc.append(''.join(str(h+1) for h in c))
 return '.'.join(cyc)
def load(t,lims,maxc,ks,restricted):
 cand=[]
 for a,(p,n) in enumerate(P):
  G=stab(p)
  for g in cgen(G):
   mg,os,oc=sysbuild([g]); 
   if len(oc)>maxc:continue
   if restricted and fmt(g) not in restricted:continue
   for k in ks:
    yy=target(k,p)[[o[0] for o in os]];dt=True
    for pp in (2,3,5,7):
     if np.any(RREF(mg,pp)@yy%pp):dt=False;break
    if not dt:continue
    cand.append((len(oc),a,fmt(g),k,g))
 cand.sort()
 print('cands',[(nc,a,i,k) for nc,a,i,k,_ in cand],flush=True)
 for nc,a,gn,k,g in cand:
  mg,os,oc=sysbuild([g]);tt=time.monotonic();status,cert=opt(mg,os,oc,k,P[a][0],lims)
  print('result',nc,a,gn,k,status,round(time.monotonic()-tt,3),flush=True)
  if cert:
   fn=path/(f'cert-{k}-{a}-{gn}.json');fn.write_text(json.dumps(cert));print('FOUND',fn,flush=True)
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('--lim',type=float,default=2);pa.add_argument('--maxc',type=int,default=400);pa.add_argument('--k',nargs='+',type=int,default=[11,31]);pa.add_argument('--g',nargs='*');args=pa.parse_args()
 load(0,args.lim,args.maxc,args.k,args.g)
