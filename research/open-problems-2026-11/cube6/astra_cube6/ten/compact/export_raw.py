from three_joint import *
import sys
def meta(c):
 raws=[z[0]for z in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(P0.parent/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())];la=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==k)for k in(1,2,3)];ch={u:sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in off};D=[]
 for line in (P0.parent/f'short_sparse/s{c}.in').read_text().splitlines():
  rr=list(map(int,line.split()));q=rr[0];H=[raws[k]for k in rr[3:q+3]];h=25-c-q;s,b,t=[sum((z&la[k]).bit_count()for z in H)+h*(3,9,12)[k]+c*(2,10,20)[k]-10*la[k].bit_count()for k in range(3)];f={u:sum(z.bit_count()-2*(z&ch[u]).bit_count()for z in H)for u in off};dd=degrees(f,(s,b,t),off);D.append([s,b,h,*dd]);
 return D
def gen(c,raw=False):
 if raw:
  X,T,idx,(lo,hi),_=snapshots(c);g=valid(T,lo,hi);idx,T,lo,hi=idx[g],T[g],lo[g],hi[g]
 else:
  f=np.load(f'/tmp/euler316seed-{c}.npz');X,T,idx,lo,hi=[f[k]for k in('X','T','ids','lo','hi')]
 D=meta(c);print(len(idx));
 for j,g in enumerate(idx):print(g,*D[g],*X[g,:35],*T[j],*lo[j],*hi[j]);
if __name__=='__main__':gen(int(sys.argv[1]),'--raw'in sys.argv)
