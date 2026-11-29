from pathlib import Path
p=Path(__file__).resolve().parent
def change(s,a,b):assert s.count(a)==1,a;return s.replace(a,b)
A=(p/'pair_double_census.cpp').read_text();A=change(A,'int main(int argc','int extra[7]={2,4,3,2,1,4,7};int main(int argc');A=change(A,'e[j]=b[j]-11*t[j]','e[j]=b[j]+extra[j]-11*t[j]');A=change(A,'assert(e[0]==e[3]&&e[1]==e[2]);','assert(e[0]==e[3]&&e[1]==e[2]+1);');A=change(A,'go(go,0,27)','go(go,0,26)');(p/'pair_one_census.cpp').write_text(A)
B=(p/'pair_pure_mitm.cpp').read_text();B=change(B,'do{pes.push_back(p);','do{int color[5]={-1,0,0,1,1};bool good=true;for(int j=0;j<5;j++)if(color[j]!=color[p[j]])good=false;if(!good)continue;pes.push_back(p);');B=change(B,'assert(ord[k][n]%120==0);ord[k][n]/=120;','assert(pes.size()==4&&ord[k][n]%4==0);ord[k][n]/=4;')
m=B.index('bool canonical(');e=B.index('template<class F>void all',m)
B=B[:m]+'''bool canonical(int k,D const&d){if(k==1)return true;if(k==5){for(auto&p:pes)for(int j=0;j<5;j++)if(d[p[j]]!=d[j]){if(d[p[j]]<d[j])return false;break;}return true;}G degree{};for(int j=0;j<10;j++)degree[edge[j][0]]+=d[j],degree[edge[j][1]]+=d[j];for(int g=1;g<int(pes.size());g++){auto&p=pes[g];G u;for(int j=0;j<5;j++)u[j]=degree[p[j]];if(u<degree)return false;if(u>degree)continue;auto&m=ep[g];for(int i=0;i<10;i++)if(d[m[i]]!=d[i]){if(d[m[i]]<d[i])return false;break;}}return true;}
'''+B[e:]
B=change(B,'assert(e[0]==e[3]&&e[1]==e[2]);','assert(e[0]==e[3]&&e[1]==e[2]+1);');B=change(B,'if(x>y&&!nocanon)continue;','/*fixed through sheet marks the A orientation, so enumerate both*/');(p/'pair_one_pure_mitm.cpp').write_text(B)
S=(p/'pair_pure_prepare.py').read_text();S=change(S,"'pair-double-orbits.txt'","'pair-one-orbits.txt'");S=change(S,'assert len(E)==53','assert E');S=change(S,"with(p/'pair-pure-mitm.in')","F=(1,0,-1,0,0,1,1)\nfor v,z in Y.items():\n if sum(F[i]for i in range(6)if v>>i&1)==1:t=add(t,z)\nwith(p/'pair-one-pure-mitm.in')");(p/'prep_one_pure.py').write_text(S)
