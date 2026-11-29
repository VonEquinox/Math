"""Exhaust all genuinely positive 11-subsets of the h<=13 true three-circuit dictionary (remaining true short supports are OPTIONAL). Necessary actual nonzero moment and a single signed source hyperplane side simultaneously constrain every label at each chosen true failed vertex. No zero or positivity is imputed to any unchosen target. Each subset solved separately before a source dictionary can be called excluded."""
from nine_six_pure_physical import h,D,L
from itertools import combinations
import subprocess,sys,os
def build():
 s=(D/'invNative.cpp').read_text().replace(' M mustNative=0;',' ');i=s.index('int JSsp[2048]');s=s[:i]+'M mustNative=0;int signedSide[64];\n'+s[i:]
 s=s.replace(' // Maximum distinct failure count', ''' for(int v=0;v<30;v++){int s=chosen[v];if(s>=0&&(mustNative&bit(s))&&(row[v]&~carrier[s])){JSreject++;return false;}if(s<0){for(M a=mustNative&~used;a;a&=a-1){int j=__builtin_ctzll(a);if(row[v]&~carrier[j])allowed[j]&=~bit(v);}}}
 // Maximum distinct failure count''')
 w=''' for(int v=0;v<30;v++){int c0=chosen[v];M check=c0>=0?(bit(c0)&mustNative):(mustNative&~used);int pAllow=0,nAllow=0;for(int l=0;l<11;l++){if(pp[v]&~zz[l])pAllow|=1<<l;if(nn[v]&~zz[l])nAllow|=1<<l;}for(M x=check;x;x&=x-1){int j=__builtin_ctzll(x),p=signedSide[j],m=(2047^carrier[j])^p;bool fwd=!(p&~pAllow)&&!(m&~nAllow);bool rev=!(p&~nAllow)&&!(m&~pAllow);if(!fwd&&!rev){if(c0>=0){gfail++;return false;}allowed[j]&=~bit(v);}}}
'''
 s=s.replace(' int facCount[32]',w+' int facCount[32]');a=s.index('mustNative=0;vector<int>profile;');b=s.index('assert(mustNative);',a)
 s=s[:a]+'''mustNative=stoull(id.substr(id.find_last_of('_')+1));assert((mustNative&~shortmask)==0&&sz(mustNative)==11);reduce0=false;
 for(M z=mustNative;z;z&=z-1){int s=__builtin_ctzll(z),outer=2047^carrier[s];assert(outer);int first=__builtin_ctz(outer),side=0;for(int x=outer;x;x&=x-1){int q=__builtin_ctz(x),m=(1<<first)|(1<<q);bool opp=false;if(q!=first)for(int j=0;j<N;j++)if((c[j]&outer)==m){opp=true;break;}if(!opp)side|=1<<q;}signedSide[s]=side;assert(side!=(2047^carrier[s]));}
 '''+s[b:]
 p=D/'trueSubset.cpp';p.write_text(s);subprocess.run(['g++','-O1','-std=c++17','-I',h,p,'-o',D/'trueSubset'],check=True)
def prep():
 from nine_six_certificate_coverage import R
 from nine_six_simple_profile import allrows
 tag={i:(ge,z,T)for i,ix,ge,du,z,T in allrows()if i in R};rows=[];K={}
 for l in (D/'reduced.dat').open():
  q=l.split();i=int(q[0])
  if i not in tag:continue
  gm,z,T=tag[i];C=sorted(map(int,q[7:]),key=lambda a:(a.bit_count(),a));M=q[4];G=[j//2 for j,s in enumerate(M)for _ in range(ord(s)-97)];assert len(G)==11
  m0=[j for j,m in enumerate(C)if m.bit_count()<4];A=[frozenset(G[k]for k in range(11)if C[j]>>k&1)for j in m0];forced={j for j,v in zip(m0,A)if z[v]==1}if T in ((1,1,2,2,2,4),(1,2,2,2,2,4)) else set()
  perms=[]
  for k in range(9):
   a=[j for j,xx in enumerate(G)if xx==k]
   if len(a)==2:
    l,u=a;m=(1<<l)|(1<<u);perms.append([C.index(c^m if ((c>>l)^(c>>u))&1 else c)for c in C])
  sets={sum(1<<j for j in t)for t in combinations(m0,11)if forced<=set(t)};U=sets.copy()
  while U:
   a=min(U);o={a}
   for g in perms:o|={sum(1<<g[j]for j in m0 if q>>j&1)for q in list(o)}
   assert o<=sets;U-=o;rows.append((i,a))
  K[i]=len(sets)
 with(L/'signed11_needed.dat').open('w') as f:
  for i,v in rows:print(i,v,file=f)
 print('PASS conditional genuine 11-mark subsets fully covering actual solutions per source, true duplicate transpositions only, raw and reduced',len(K),sum(K.values()),len(rows),flush=True)
def run(k,st,cap):
 from collections import defaultdict
 need=defaultdict(list)
 for l in(L/'signed11_needed.dat').open():
  j,m=map(int,l.split())
  if j%st==k:need[j].append(m)
 selected={};rk={}
 for l in (D/'reduced.dat').open():
  r=l.split();idx,ci=map(int,r[:2])
  if idx in need:selected[idx]=r;rk[ci]=None
 tr=list(combinations(range(9),3))
 for j,l in enumerate((D/'rankcharts.dat').open()):
  if j not in rk:continue
  x=list(map(int,l.split()));U=[sum(1<<i for i in q)for q,v in zip(tr,x[2:])if v];rk[j]=[3 if any(u&~a==0 for u in U)else min(a.bit_count(),2)for a in range(512)]
 hd=(D.__class__('/tmp/ico_gall30.dat')).read_text().splitlines();hd=hd[:3+int(hd[2])];dst=L/f'signedRun{k}.log';past=set()
 if dst.exists():
  for l in dst.open():
   if l.endswith('NONE\n'):
    _,i,m=l.split()[0].split('_');past.add((int(i),int(m)))
 B=[]
 def emit(f):
  if B:
   data='\n'.join(hd+[str(len(B))]+[line for q in B for line in q])+'\n';subprocess.run([D/'trueSubset',str(cap),'8'],input=data,text=True,check=True,stdout=f,env=dict(os.environ,ICO_MINFAILED='11'));B.clear()
 with dst.open('a')as f:
  for idx,r in selected.items():
   N=int(r[5]);C=sorted(map(int,r[7:]),key=lambda x:(x.bit_count(),x));index={q:j for j,q in enumerate(C)};G=[];prs=[]
   for j,mark in enumerate(r[4]):
    n=ord(mark)-97;off=len(G);prs+=list(combinations(range(off,off+n),2));G+=[j//2]*n
   assert len(G)==11 and N==len(C);perms=[[index[q^((1<<i)|(1<<j))if((q>>i)^(q>>j))&1 else q]for q in C]for i,j in prs]
   for m in need[idx]:
    if (idx,m)in past:continue
    B.append([f'nineD_{idx}_{m} {N} '+' '.join(map(str,C))+f' {len(perms)}',*[' '.join(map(str,v))for v in perms],str(len(prs))+' '+' '.join(str(i)for q in prs for i in q),' '.join(map(str,G+rk[int(r[1])]))])
    if len(B)==3:emit(f)
  emit(f)
if __name__=='__main__':
 if len(sys.argv)==1:build();prep()
 else:run(*map(int,sys.argv[1:]))
