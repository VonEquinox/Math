from ten_eight_os_atlas import *
import inspect,subprocess
def input4():
 with(P/'deg4_indraw.dat').open('w')as f:
  for i,(H,T,Y)in enumerate(patterns()):print(i,*fixed(H,T,Y),file=f)
def finish(de):
 raw=(P/(f'deg3_e{de}_raw.dat'if de<=4 else'deg4_indraw.dat')).read_text().splitlines();ans=(P/(f'deg3_e{de}_comps.dat'if de<=4 else'deg4_indcomps.dat')).read_text().splitlines();rr=[list(map(int,l.split()[1:]))for l in raw];W={}
 for l in ans:
  t,v=map(int,l.split());a=rr[t];c=0;u=[]
  for s in a:
   if s!=9:u.append(s);continue
   u.append(1 if v>>c&1 else -1);c+=1
  assert v<1<<c;W.setdefault(tuple(u),t)
 if de>4:
  old={tuple(a[1])for a in json.load(gzip.open(P/'degree4_full_charts.gz','rt')).values()};assert set(W)==old;print('PASS independent C++ GP completions match all',len(old));return
 # Source W already signed in the grid table; all eleven short circuits must be genuine for degree-three doubled pencil.
 src=inspect.getsource(native).replace('sg=[1,1,1,1,-1,1,-1,1,-1,1,-1]','sg=[1]*11').replace('assert sh==12','assert sh==11').replace('assert len(A)==len(B)==len(O)==4','assert len(A)==len(B)==3 and len(O)==5');src=src[:src.index(' for m in B:')]+''' mask=(1<<11)-1;t=[f'g{key}_{nid}_{mask} {N} '+' '.join(map(str,C))+' 1',' '.join(map(str,flip)),'1 0 1',rankline,' '.join(map(str,sides))];P.append([mask,*t])
 return N,P
''';env=globals()|dict(key=de);exec(src,env);mk=env['native'];out={};hist=Counter();info={};lookup={}
 # Coalesce identical physical source rank tables, mandatory signs and true positive circuits, using LITERAL ordered record match, not only equal h,N.
 for a,(w,t)in enumerate(W.items()):
  n,rows=mk(w,a);hist[n]+=1
  if n<30 or not rows:continue
  f,s,*rest=rows[0];ks=(s[s.index(' '):],*rest)
  if ks in lookup:continue
  lookup[ks]=a;out[a]=rows;info[a]=(t,w,n)
 with gzip.open(P/f'deg3_e{de}_native.gz','wt')as f:json.dump(out,f,separators=(',',':'))
 with gzip.open(P/f'deg3_e{de}_charts.gz','wt')as f:json.dump(info,f,separators=(',',':'))
 with(P/f'deg3_e{de}_star.dat').open('w')as f:
  for i,rows in out.items():
   q=rows[0][1].split();n=int(q[1]);print(i,0,0,0,'d3',n,11,*q[2:2+n],file=f)
 print('PASS signed E degree',de,'unique full raw sign charts',len(W),'native size distribution',dict(sorted(hist.items())),'distinct eligible ACTUAL-native rank/circuit requirements',len(out),flush=True)
if __name__=='__main__':input4()if sys.argv[1]=='raw4'else finish(int(sys.argv[1]))
