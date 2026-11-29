"""A positive-certificate search ONLY for the remaining 20/23-plane frontier values.
Every purported positive checked with raw incidence. A search stop is not a lower bound."""
exec(open('four_whole_frontier.py').read().split('out={}')[0]);rng=np.random.default_rng(6217);VV=np.asarray([I(z) for z in V]);out={}
for m in [20,23]:
 r=max(0,m-(5*m-70)//2);ans=None
 for rep in range(24):
  if ans:break
  for v in range(3,14):
   if ans:break
   if v>m-r:continue
   for k in range(m-r-v+1):
    t=m-r-v-k;U=2*r+2*v+3*t-35;P=6*r+6*k+2*v-70
    if U<0 or P<0 or U+P>2:continue
    sel=rng.integers(0,len(V),size=(18000,v));base=VV[sel].sum(axis=1,dtype=np.int16)
    for mult in cwr(range(k+1),5):
     if sum(mult)!=k:continue
     hk=np.array(mult,np.int16);pair=k-hk[ii]-hk[jj]
     for ev in pieces(P,10):
      hd=7+ev-base[:,5:]-pair;dg=hd@B.T-2*r;z=dg[:,ii]+dg[:,jj]-hd;ok=(z.min(1)>=0)&(z%2==0).all(1)&((z@B.T)==2*dg).all(1)&(z.sum(1)==2*r)
      if not ok.any():continue
      for eu in pieces(U,5):
       rem=7+eu-base[:,:5]-dg;hit=np.flatnonzero(ok&(rem.min(1)>=0)&(rem.max(1)<=t)&(rem.sum(1)==3*t));
       if not len(hit):continue
       j=int(hit[0]);d=rem[j].copy();xx=[V[i] for i in sel[j].tolist()];
       for i,ct in enumerate(mult):xx.extend([K[i]]*ct)
       for e,ct in zip(E,z[j]//2):xx.extend([cut[e]]*int(ct))
       for _ in range(t):
        s0=tuple(sorted(np.argsort(-d)[:3].tolist()));assert d[list(s0)].min()>=1;xx.append(single[s0]);d[list(s0)]-=1
       assert len(xx)==m and all(s in R for s in xx) and sum(I(h) for h in xx).min()>=7 and sum(w(h)<12 for h in xx)==m-r;ans=xx;out[m]=ans;print('WITNESS',m,'raw nonunit',m-r,'high classes (cuts,K4,V,T)',(r,k,v,t),'iteration',rep,flush=True);break
      if ans:break
     if ans:break
    if ans:break
  if not ans:print('unfinished search',m,rep,flush=True)
 if ans:open('four-k7-extra-frontier-witnesses.json','w').write(json.dumps(out,indent=1)+'\n')
