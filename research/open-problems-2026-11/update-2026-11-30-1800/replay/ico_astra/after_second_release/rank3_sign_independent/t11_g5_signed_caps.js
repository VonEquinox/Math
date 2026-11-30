
function h55ProjectionMaximum(){
 const A=[-2,-1,1,2],cap=Array(5).fill(0),hist=Array.from({length:5},()=>new Set());
 for(let s=0;s<16;s++)for(const e of [-1,1]){
  const a=A.map((u,i)=>(s>>i&1)?[u,1]:[-u,-1]).concat([[e,0]]);
  const t=(i,j)=>Math.sign(a[i][0]*a[j][1]-a[i][1]*a[j][0]);
  const q=C([0,1,2,3,4],3).filter(([i,j,k])=>t(i,j)===t(j,k)&&t(j,k)===t(k,i)).length;
  cap[pop(s)]=Math.max(cap[pop(s)],q);hist[pop(s)].add(q);
 }
 return {cap,hist:hist.map(A=>[...A].sort())};
}
function h55SignRosters(){
 const {cap,hist}=h55ProjectionMaximum(),raw=g55abstract().M,out=[];
 for(const roster of raw){
  const m=Math.max(...roster.map(pop)),T=roster.map(z=>C(Array.from({length:11},(_,i)=>i).filter(i=>z>>i&1),3));
  const st={roster,hasSharedRoot:roster.some(z=>z&1),counts:{},quota:{},sig:[]};
  for(let p=0;p<256;p++)for(const f of [[1,1],[1,-1],[-1,1],[-1,-1]]){
   const A=[[0,0],...H55A.map((_,i)=>[0,p>>i&1?1:-1]),...H55B.map((_,i)=>[p>>(i+4)&1?1:-1,0]),[1,1],f];
   const v=T.map(q=>q.filter(S=>[0,1].every(i=>{
    const W=S.map(j=>A[j][i]);return W.every(x=>!x)||W.some(x=>x>0)&&W.some(x=>x<0);
   })).length);
   if(v.includes(0))continue;
   const a=cap[pop(p&15)],b=cap[pop(p>>4)];
   if(!a||!b)continue;
   for(const k of m===4?[3,4]:[3]){
    if(k===4&&v[roster.findIndex(z=>pop(z)===4)]<2)continue;
    if(a+b+k<11)continue;
    st.counts[k]=(st.counts[k]??0)+1;
    st.sig.push([k,p,f,a,b,v]);
    for(let p0=1;p0<=a;p0++)for(let q=1;q<=b;q++)if(p0+q+k>=11){
     const r=[k,p0,q].join(',');st.quota[r]=(st.quota[r]??0)+1;
    }
   }
  }
  out.push(st);
 }
 return {cap,hist,out};
}
