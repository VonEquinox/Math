from polar_ranktwo_three_forest import *
def make(D,B):
 e=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in D];full=(1<<len(e))-1;P=prlist(D);xs=[];memo={}
 @lru_cache(None)
 def mark(r,c):return sum(1<<k for k,(i,j)in enumerate(e)if r>>i&c>>j&1)
 for ix,p in enumerate(P):
  if len(p)>4 or any(sum(t>>j&1 for t in p)>2 for j in D):continue
  z=[]
  for d,pr in components(D,p):
   if(d,pr)not in memo:
    q=calc(d,ix,pr,B);assert q is not None;a=maxim(reduce(or_,(mark(r,c)for r,c in y),0)for _,y in q.get('face_tuples',[]));memo[d,pr]=a;print('D',D,'edge forest',d,pr,'field dim/rays',q['dim'],q['rays'],'chambers/max',len(q.get('face_tuples',[])),len(a),flush=True)
   z.append(memo[d,pr])
  xs.append({'ip':ix,'s':len(p),'groups':[[str(a)for a in v]for v in z]})
 key='_'.join(map(str,D));Path('polar_ranktwo2_scopes_'+key+'.json').write_text(json.dumps({'D':D,'E':e,'profiles':xs},separators=(',',':'))+'\n')
def main():
 _,_,m,U=pre([]);ix=ref(list(zip(*U)))[0];B=[U[i]for i in ix]
 for D,sz in reps(2):make(D,B)
if __name__=='__main__':main()
