from pathlib import Path
s=Path('six_exact_lp.cpp').read_text();z=s.index('  NR=rhs.size();')
s=s[:z]+'''  assert(K==7&&M==18);int e=pc(graph);array<U,21>m{};int ei=0;for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){int vi=0;for(int y=1;y<128;y++)if(pc(y)<=3){if(!((y>>a^y>>b)&1))m[ei]|=1ULL<<vi;vi++;}ei++;}
  for(int ep=0;ep<21;ep++)if((graph>>ep&1)&&e<7){vector<int>x;for(U v:cols)x.push_back(pc(v&m[ep])==16);add(1,7-e,x);}
  for(int t=17;t<=39;t++){vector<int>x;for(int j:ids)x.push_back((wt[j]<60&&wt[j]<=t)+(wt[j]<60&&wt[j]<=79-t));add(-1,2,x);}
  {vector<int>x;for(int j:ids)x.push_back(wt[j]<60);add(-1,2,x);}
'''+s[z:];Path('six_conditional_lp.cpp').write_text(s)
s=Path('six_lp_first.py').read_text();a=s.index('  if plusrows:A=')
s=s[:a]+'''  e=g.bit_count()
  if e<7:
   for ep in range(21):
    if(g>>ep)&1:
     y=(im[ids]>>ep)&1;plusrows.append(y);r.append(7-e)
  sw=weights[ids]
  for t in range(17,40):
   val=2-(sw<=t).astype(np.int16)-((sw<60)&(sw<=79-t)).astype(np.int16)
   if val.min(initial=2)>=2:continue
   plusrows.append(val);r.append(2*h-2)
  plusrows.append((sw==60).astype(np.int16));r.append(h-2)
'''+s[a:]
i=s.index("if __name__=='__main__':");s=s[:i]+'''from itertools import combinations
E=list(combinations(range(7),2));tr=[sum(1<<E.index(x)for x in combinations(z,2)) for z in combinations(range(7),3)];done={int(l.split()[0])for l in open('six7-feas0.log')if ' cert 1 'in l};V=[x for x in range(1,128)if x.bit_count()<=3];levels=np.array([(10,2,1)[x.bit_count()-1]for x in V],np.int16);weights=rawA.astype(np.int16)@levels;im=np.zeros(len(masks),np.int32)
for l in open('conditional-cut-impact.dat'):
 j,m=map(int,l.split());im[j]=m
dest=P/'cut7-new';dest.mkdir(exist_ok=True);xs=open('cut7-new.in','w')
for i,(g,h,off,n,d) in enumerate(G):
 if i in done or any(g&z==z for z in tr) or g.bit_count()>10:continue
 old=np.load(P/f'six7-col1/g{i}.npy');ids=old[weights[old]>=17];new,hist=compute(i,ids,True);np.save(dest/f'g{i}.npy',new);print(i,len(new),*new,file=xs,flush=True);print(i,g.bit_count(),len(old),'->',len(new),hist[-1:] or '',flush=True)
''';Path('cut7_price.py').write_text(s)
