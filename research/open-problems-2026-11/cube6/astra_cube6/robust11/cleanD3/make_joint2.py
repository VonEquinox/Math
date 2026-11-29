from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'joint.cpp').read_text();chunk='''
 // Integral Minkowski necessity for all single projected-cell coordinates, and polar pairs of coordinates.
 vector<int>Z;int countStates=0;for(int i=0;i<7;i++)if(U>>i&1)countStates+=act[dep][i].size();for(int h=0;h<d;h++)if(sumlo[h]<sumhi[h])Z.push_back(h);
 for(int h:Z){unsigned __int128 a=1;for(int i=0;i<7;i++)if(U>>i&1){unsigned bits=0;for(auto&w:mem[dep][i])bits|=1u<<int(w.x[h]);unsigned __int128 b=0;while(bits){int shift=__builtin_ctz(bits);b|=a<<shift;bits&=bits-1;}a=b;}if(!(a>>want[h]&1)){gint++;return false;}}
 if(countStates<=2500){for(int hj=0;hj<(int)Z.size();hj++)for(int hk=0;hk<hj;hk++){int j=Z[hj],k=Z[hk],minP=0,maxP=0,minM=0,maxM=0;
  for(int i=0;i<7;i++)if(U>>i&1){int pm=127,px=-127,mm=127,mx=-127;for(const auto&w:mem[dep][i]){int v=w.x[j]+w.x[k],f=w.x[j]-w.x[k];pm=min(pm,v);px=max(px,v);mm=min(mm,f);mx=max(mx,f);}minP+=pm;maxP+=px;minM+=mm;maxM+=mx;}
  if(minP>want[j]+want[k]||maxP<want[j]+want[k]||minM>want[j]-want[k]||maxM<want[j]-want[k]){gpolar++;return false;}}}
'''
t=' for(int i=0;i<7;i++)if(U>>i&1){auto&dom=act[dep][i];auto&t=mem[dep][i];int n=0,can[6]{};'
assert t in s;s=s.replace(t,chunk+t).replace('long long gcalls,ghall','long long gint,gpolar,gcalls,ghall').replace('<<" hall "<<ghall','<<" integral "<<gint<<" polar "<<gpolar<<" hall "<<ghall');(p/'joint2.cpp').write_text(s);(p/'joint2_control.cpp').write_text((p/'rigorous_control.cpp').read_text().replace('"joint.cpp"','"joint2.cpp"'))
