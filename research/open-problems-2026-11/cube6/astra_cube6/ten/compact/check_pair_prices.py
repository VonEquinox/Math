from codegree_prices import *
rng=random.Random(20261128);args=[]
for z in range(250):
 c=rng.randrange(20);b=rng.randrange(16)
 tris=[rng.choice(U)for i in range(c)];pairs=[rng.choice(E)for i in range(b)]
 tt=[sum(bool(u&(1<<i))for u in tris)for i in range(7)];pp=[sum(bool(u&(1<<i))for u in pairs)for i in range(7)];co={e:sum(u&e==e for u in tris)for e in E}
 R=[sum(pairs.count(e)-co[e]for e in E if e&u==e)-tris.count(u)+3*rng.randrange(-8,9)for u in U]
 for e in E:
  i,j=[k for k in range(7)if e>>k&1]
  assert co[e]%3==(pp[i]+pp[j]-2*tt[i]-2*tt[j]-sum(r for r,u in zip(R,U)if e&u==e))%3
 args.append((R+[c%3],tt,co))
X=np.array([r for r,t,co in args],dtype=np.int16)
for ww in [(1,1,1),(1,1,3),(1,2,1),(1,2,2),(1,2,4),(1,1,5),(2,2,1),(2,3,1),(1,1,9)]:
 a,b,c=ww;D,w,maps=solvep(ww)
 for i,j,M in maps:
  lower=D[((X@M.T)%3)@w];physical=np.array([a*t[i]+b*t[j]+(c-a-b)*co[(1<<i)|(1<<j)]for R,t,co in args])
  assert np.all(physical>=lower)
print('PASS 250 independently drawn genuine triple/pair multigraphs x every mark placement x all nine nonlinear costs and codegrees congruences')
