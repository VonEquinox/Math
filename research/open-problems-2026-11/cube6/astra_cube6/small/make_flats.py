from pathlib import Path
s=Path('sig_moments.cpp').read_text()
at=s.index('}\nstruct Cas{')
s=s[:at]+''' // All affine F2-flat fibers for up to three parity coordinates, not
 // assumed Euclidean slices: used only as honest 0/1 test weights on the 63 points.
 int cutdim=getenv("CUBE_MOMENT_DIM")?atoi(getenv("CUBE_MOMENT_DIM")):2;
 vector<U> W(64);for(int a=0;a<64;a++)for(int j=0;j<63;j++){int x=vs[j];if(x&64)x^=127;if(pc(x&a)&1)W[a]|=1ull<<j;}
 const U FULL=(1ull<<63)-1;set<U> ff;
 for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)if((a^b)>b){
  for(int u=0;u<2;u++)for(int v=0;v<2;v++)ff.insert((u?W[a]:~W[a])&(v?W[b]:~W[b])&FULL);
  if(cutdim>=3)for(int c=b+1;c<64;c++){if(c==(a^b))continue;array<int,7>z={a,b,a^b,c,a^c,b^c,a^b^c};sort(z.begin(),z.end());int x0=z[0],x1=z[1],x2=0;for(int v:z)if(v!=x0&&v!=x1&&v!=(x0^x1)){x2=v;break;}if(a!=x0||b!=x1||c!=x2)continue;
   for(int u=0;u<2;u++)for(int v=0;v<2;v++)for(int t=0;t<2;t++)ff.insert((u?W[a]:~W[a])&(v?W[b]:~W[b])&(t?W[c]:~W[c])&FULL);}
 }
 for(U x:ff)add({x,0,0},{1,0,0});
''' + s[at:]
# Explicit overrun guard in the bitset proof: normalized nonnegative ranges smaller than NN.
s=s.replace('targets[q]=T;tarBase[q]=b;', 'int mxE=0;for(int l=1;l<=3;l++)mxE+=E[l]*(ehit[q][l].back()-ehit[q][l].front());assert(mxE<NN);targets[q]=T;tarBase[q]=b;')
s=s.replace('B tt=tarBase[q]>=base?', 'int ma=0;for(int a=0;a<G;a++)ma+=c.n[a]*opts[a].back();assert(ma<NN);B tt=tarBase[q]>=base?')
Path('sig_flats.cpp').write_text(s)
