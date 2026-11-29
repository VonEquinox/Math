"""Cold rebuild last independent W/B cross-check. No frozen solver result used. Flags: --raw will additionally launch fresh actual W-lift trials; --raw-only skips signed phase."""
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement,permutations
import argparse,sys,tempfile,subprocess,hashlib,collections
p=Path(__file__).resolve().parent;a=argparse.ArgumentParser();a.add_argument('--raw',action='store_true');a.add_argument('--raw-only',action='store_true');args=a.parse_args();rkey='b0f7d1d22c981fa0e943b2441b53cdc116efb8f7769db1d46a5da9cd900ec9f0';T=list(combinations(range(7),3));idx={q:i for i,q in enumerate(T)};G=[tuple(idx[tuple(sorted(u[i]for i in q))]for q in T)for u in permutations(range(7))];assert len(G)==5040
def ck(cmd,f=None,**kw):return subprocess.run([str(t)for t in cmd],stdout=f,check=True,**kw)
with tempfile.TemporaryDirectory()as q:
 w=Path(q);gen=w/'gen';rawg=w/'col';ck(['g++','-std=c++17','-O2',p/'triangle_prices_compact.cpp','-o',rawg]);s=subprocess.check_output([rawg,'1','16'],text=True);lines=[l for l in s.splitlines()if l.startswith('leaf ')and int(l.split()[1])%3==1];assert len(lines)==78
 s=next(l for l in lines if hashlib.sha256(l.encode()).hexdigest()==rkey);r=[0]*35
 for pair in s.split()[5:]:
  t,v=map(int,pair.split(':'));r[idx[t//100,t//10%10,t%10]]=v
 orb={bytes(r[j]for j in g)for g in G};assert len(orb)==int(s.split()[3])==315;print('PASS fresh raw C3 graph generator all 78 needed colours cap16; last actual S7 orbit315',flush=True)
 job=next(l for l in(p/'degrees-wide.jobs').read_text().splitlines()if l.startswith('849-3 '));j=w/'job';j.write_text(job+'\n')
 if not args.raw_only:
  ex=w/'signed';j0=w/'full';j1=w/'restricted';ck(['g++','-std=c++17','-O2',p/'signed_triangle_images.cpp','-o',gen]);ck([sys.executable,'-B',p/'build_undirected_y.py',ex,'signed'])
  verts=[]
  def gen0(a,n):
   if len(a)==6:verts.append(a+(1-n,));return
   for i in range(n+1):gen0(a+(1-i,),n-i)
  gen0((),5);assert len(verts)==462
  for pi,kk,hh in ((4,6,2),(5,8,5)):
   v=subprocess.check_output([ex,p/f'plant{pi}.jobs',p/f'plant{pi}.signed-only','-1','1'],text=True);a0=next(q for q in v.splitlines()if q.startswith('TRUE '));H=[verts[int(r)]for r in a0.split('ids ')[1].split()];q=int(a0.split(' marked ')[1].split()[0])
   for zz in range(128):
    cnt=sum(sum(row[i]for i in range(7)if zz>>i&1)==1 for row in H);assert cnt==0 if zz in(0,127)else cnt==hh if zz in(q,127^q)else cnt==kk if min(zz.bit_count(),(127^zz).bit_count())==1 else cnt>=kk
   print('PASS blind freshly compiled true 128-point signed control',pi,flush=True)
  with j0.open('w')as out:ck([gen,13,25,2],out)
  ck([sys.executable,'-B',p/'audit_signed_potential.py',j0,13,25,2]);num=cnt=0
  with j1.open('w')as out:
   for l in j0.read_text().splitlines():
    if l.startswith('SUMMARY'):assert int(l.split()[-1])==num==122859;break
    data=tuple(map(int,l.split()[1:]));num+=1
    if bytes(x%3 for x in data)in orb:print(l,file=out);cnt+=1
   assert cnt==111;print('SUMMARY 13 25 2 RESIDUE-RESTRICTED '+rkey+' integralB '+str(cnt),file=out)
  v=subprocess.check_output([ex,j,j1,'-1','1'],text=True);print(v,end='');z=v.splitlines()[-1].split();assert z[:8]==['SIGNED_POTENTIAL','849-3','tier','-1','mode','1','verdict','NO']and z[-2:]==['actual-oriented','0']and z[8:12]==['allB','111','tierB','111'];print('PASS independent from zero physical111/111',flush=True)
 if args.raw or args.raw_only:
  x=w/'fix';base=w/'base';mob=w/'mob';star=w/'star';joint=w/'joint';ck([sys.executable,'-B',p/'build_affine_y.py',base,'signed']);ck([sys.executable,'-B',p/'build_reconstruct_y.py',mob,base.with_suffix('.cpp')]);ck([sys.executable,'-B',p/'build_native_margins.py',star,mob.with_suffix('.cpp')]);ck([sys.executable,'-B',p/'build_joint_marks.py',joint,star.with_suffix('.cpp')]);ck([sys.executable,'-B',p/'build_fixed_n41.py',x,joint.with_suffix('.cpp')])
  for nm in ['plant4','plant5','plant-p0delta5']:ck([sys.executable,'-B',p/'verify_special_starline.py',x,nm])
  stab=[g for g in G if tuple(r[i]for i in g)==tuple(r)];seen=set();jobs=[]
  for t in combinations_with_replacement(range(35),2):
   if t in seen:continue
   a=list(r);mini={tuple(sorted(g[i]for i in t))for g in stab};assert mini.isdisjoint(seen);seen|=mini
   for i in t:a[i]+=3
   jobs.append(job+' '+' '.join(map(str,a)))
  assert len(jobs)==82 and len(seen)==630;v=subprocess.check_output([x],input='\n'.join(jobs)+'\n',text=True);out=[t for t in v.splitlines()if t.startswith('COMPLETE ')];assert len(out)==82 and all(t.startswith('COMPLETE 849-3 NO P 4 T 11 ')and t.endswith('orientations 0')for t in out);print('PASS all physically rederived W+3 lift-classes82/82 from630',flush=True)

