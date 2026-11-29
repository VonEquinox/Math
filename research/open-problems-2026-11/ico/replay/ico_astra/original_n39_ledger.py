from full_nine_frontier import *
def blockcert(T,key):
 f=T/f'blockmarks_{key}.gz'
 if not f.exists():return set()
 X=json.load(gzip.open(f,'rt'));ret={int(i):{s[0]for s in xx}for i,xx in X.items()}
 for h0 in T.glob(f'blockmarks_{key}_*.log'):
  for l in h0.open():
   q=l.split()
   if q and q[-1]=='NONE':
    p,i,m=q[0].split('_');i,m=int(i),int(m);assert p=='b'+key and m in {z[0]for z in X[str(i)]};ret[i].discard(m)
 return {i for i,z in ret.items()if not z}
def run(n=39):
 main();T=h/'nine_true_top';key=f'n{n}';R={int(x[0]):tuple(x[1:])for l in(h/f'nine_allpure/byN/n{n}.dat').open()if(x:=l.split())};G={int(a[0]):sum(v=='0'for v in a[4:])for l in(h/'nine_nondouble/charts.dat').open()if(a:=l.split())};p=json.load((T/f'status{n}.json').open());done=blockcert(T,key)|marked(T,key)|{i for i in R if p[str(i)]};
 if n==38:
  from nine38_exact_status import summary as exacttrue
  done|=exacttrue()
  jf=T/'exactstatus38.json'
  if jf.exists():
   from nine38_joint_status_ledger import collect as f38
   done|=f38()[1]
 if n==37:
  from nine37_true_h11_fast import cert as old37
  done|=old37()
  if (T/'exactstatus37.json').exists():
   from nine37_joint_status_ledger import collect as f37
   done|=f37()[1]
 proven={R[i]for i in done}
 EQ={}
 for k in (0,1):
  E0={int(a[0]):tuple(a[1:])for l in(D/f'type{k}.dat').open()if(a:=l.split())};rem=set(json.load((D/f'finalpending{k}.json').open()))-blockcert(D,f'e{k}');proven.update(z for i,z in E0.items()if i not in rem);
  if n in (37,38):
   rem={i for i in rem if int(E0[i][4])<=n};proven.update(z for i,z in E0.items()if i not in rem);
  EQ[k]=(E0,rem)
 pending={i for i,q in R.items()if q not in proven and G[int(q[0])]>=8};print('Native N FULL',n,len(R),'excluded',len(R)-len(pending),'PENDING',len(pending),dict(sorted(Counter(G[int(R[i][0])]for i in pending).items())));(T/f'pending{n}_final.json').write_text(json.dumps(sorted(pending)));proven.update(q for i,q in R.items()if i not in pending)
 for k,(E0,R0)in EQ.items():
  p={i for i in R0 if E0[i]not in proven};print('EIGHT REFINED',k,len(E0),'REMAIN',len(p),'TOTAL CIRCUITS',dict(sorted(Counter(int(E0[i][4])for i in p).items())));(D/f'pending{n}_e{k}.json').write_text(json.dumps(sorted(p)))
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 39)
