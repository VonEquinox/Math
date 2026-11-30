'use strict';
const fs=require('fs'),path=require('path'),args=process.argv.slice(2),[r,k,raw,marks,mod,shard]=args.filter(x=>!x.startsWith('--')),rev=args.includes('--reverse'),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 jl=f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),read=f=>fs.readFileSync(path.join(__dirname,f),'utf8'),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),A=new Map(jl(raw).map(x=>[key(x),x])),
 ROWS=jl(marks).flatMap(x=>(x.marks??[]).map((w,i)=>[key(x),w,i])).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 U=new Function('load','REVERSE',read('t11_hidden_q7_strict.js')+read('t11_h6_g5_four_low_high_joint_carry.js')+read('t11_h6_g5_four_low_direct_fixed_value.js')+'\nreturn [testHighG5Four,jointG5Four];')(()=>[V,F,Q,K],rev);
const st={};for(const [id,W,mid]of rev?ROWS.slice().reverse():ROWS){
 const x=A.get(id),high=U[0]({marks:W},x,rev,null),key=high.status;
 if(key!=='open'){
  st['high-'+key]=(st['high-'+key]??0)+1;
  console.log(JSON.stringify({id,mid,step:'high',...high},(_,v)=>typeof v==='bigint'?String(v):v));continue;
 }
 const low=U[1](x,W,null,rev,null,high.fixed),j=low.status;
 st['low-'+j]=(st['low-'+j]??0)+1;
 console.log(JSON.stringify({id,mid,step:'low',fixed:high.fixed.map(a=>a.filter(Boolean).length),...low},(_,v)=>typeof v==='bigint'?String(v):v));
}
console.log(JSON.stringify({summary:st}));
