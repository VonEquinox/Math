"""Two exact alternatives for a width10 punctured slack and its opposite (polar) 5D shore:
case 1 is a fixed 29-facet,31-vertex widened polytope. Case 2 has 32 distinct real extremes known to exist, of which positions of exactly two can slide on certified edges. Geometry tests involving those two are weakened, never fixed at the old vertices."""
from pathlib import Path
from itertools import combinations
from fractions import Fraction
import os,subprocess,sys,types
h=Path(__file__).resolve().parent;D=h/'puncture10'
def setup():
 from punctured_cap_geometry import pts
 from refined_cnf import load
 from reflection_search import G
 from construct_ico import cross,sub,dot,O,sign,U
 old,q=pts();S=load(False);orig={i:old[i]for i in range(32)}
 for case in (1,2):
  n=(31,32)[case-1];fin=[i for i in range(32)if case==2 or i not in(1,3)]+([32]if case==1 else[]);assert len(fin)==n;inv={i:j for j,i in enumerate(fin)};U0={inv[i]for i in(1,3)}if case==2 else set();V=[q if i==32 else old[i]for i in fin];sets=[{t for t,i in enumerate(fin)if (j in(8,14,20,26)if i==32 else S[i][j]==O)}for j in range(1,30)];F={sum(1<<k for k in v)for v in sets if len(v)>=2};F|={sum(1<<k for k in a&b)for a,b in combinations(sets,2)if len(a&b)>=2};F=sorted(F);quad=[]
  for a,b,c,d in combinations(range(n),4):
   if {a,b,c,d}&U0 or dot(cross(tuple(sub(x,y)for x,y in zip(V[b],V[a])),tuple(sub(x,y)for x,y in zip(V[c],V[a]))),tuple(sub(x,y)for x,y in zip(V[d],V[a])))==O:quad.append((a,b,c,d))
  head=[f'{n} {len(F)}',' '.join(map(str,F)),str(len(quad)),*[' '.join(map(str,v))for v in quad]];(D/f'header{case}.dat').write_text('\n'.join(head)+'\n')
  if case==1:
   s0=(h/'gale_chords.py').read_text();a=s0.index(' V=vs if n==30 else');b=s0.index(' D=list(combinations',a);s0=s0[:a]+' V=V0\n'+s0[b:];a=s0.index('raw=Path(');b=s0.index(' points={}',a);s0=s0[:a]+'cop=set(quad0)\n'+s0[b:];s0=s0.replace("f'/tmp/ico_chords{n}.dat'","outpath");mod={'__name__':'chords_dynamic','V0':V,'quad0':quad,'outpath':str(D/'chords31.dat')};exec(s0,mod);mod['run'](n)
  rr=sorted(set(min(inv[32 if i==32 else g[i]]for g in G if g[32]==0)for i in fin));p=(D/'physical.cpp').read_text();a=p.index('for(int t0:vector<int>{');b=p.index('}){if(yes||timeout0)break;',a);p=p[:a]+'for(int t0:vector<int>{'+','.join(map(str,rr))+p[b:];p=p.replace('string("/tmp/ico_chords")+to_string(n)+".dat"','"'+(str(D/'chords31.dat')if case==1 else'/tmp/ico_chords32.dat')+'"')
  if case==2:
   p=p.replace('bool putline(int T,int l){','bool putline(int T,int l){if(unknownChord[l])return true;').replace('bool putline(int T,int l){','bool unknownChord[496]{};bool putline(int T,int l){')
   x='assert(fi);if(doCyclic){';a=p.index(x)+len('assert(fi);');p=p[:a]+'''for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(i==1||i==3||j==1||j==3)unknownChord[chordix[i][j]]=true;'''+p[a:];p=p.replace('cx[chordix[i][j]][chordix[k][h]]>0','(unknownChord[chordix[i][j]]||unknownChord[chordix[k][h]]||cx[chordix[i][j]][chordix[k][h]]>0)')
  f=D/f'true{case}.cpp';f.write_text(p);exe=f'/tmp/ico10realV2_{case}';xp=exe+'_new';subprocess.run(['g++','-O3','-std=c++17',f,'-o',xp],check=True);os.replace(xp,exe)
  print('PASS true branch',case,'real distinct extreme marks',n,'variable positions',sorted(U0),'known face subset predicates',len(F),'admitted planar configurations',len(quad),'physical target-stabilizer representatives',rr,flush=True)
def run(case,k,step,cap):
 s=(h/'punctured_ten_planar.py').read_text().replace("D/'header.dat'","D/f'header{case}.dat'").replace("D/f'physical{k}.log'","D/f'trueV2_{case}_{k}.log'").replace("'/tmp/ico10Punc'", "f'/tmp/ico10realV2_{case}'").replace('if ix%step!=k:continue','if ix%step!=k or int(l.split()[2])<n0:continue')
 d={'__name__':'branch','__file__':str(h/'punctured_ten_planar.py'),'case':case,'n0':(31,32)[case-1]};exec(s,d);d['run'](k,step,cap)
if __name__=='__main__':
 if len(sys.argv)==1:setup()
 else:run(*map(int,sys.argv[1:]))
