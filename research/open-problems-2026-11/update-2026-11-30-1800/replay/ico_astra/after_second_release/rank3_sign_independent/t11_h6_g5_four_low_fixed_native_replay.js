'use strict';
const fs=require('fs'),path=require('path'),args=process.argv.slice(2),[r,k,raw,marks,cid]=args.filter(x=>!x.startsWith('--')),rev=args.includes('--reverse'),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 jl=f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),read=f=>fs.readFileSync(path.join(__dirname,f),'utf8'),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),A=new Map(jl(raw).filter(x=>x.T).map(x=>[key(x),x])),
 W=jl(marks).flatMap(x=>(x.marks??[]).map((w,i)=>[key(x),w,i])),
 U=new Function('load','REVERSE',read('t11_hidden_q7_strict.js')+read('t11_h6_g5_four_low_high_joint_carry.js')+read('t11_h6_g5_four_low_fixed_native.js')+'\nreturn [testHighG5Four,g5FourFixedNative];')(()=>[V,F,Q,K],rev);
const st={};for(const [id,w,mid]of rev?W.slice().reverse():W){
 if(cid!==undefined&&Number(cid)!==mid)continue;
 const x=A.get(id),high=U[0]({marks:w},x,rev,null);
 if(high.status!=='open'||!high.fixed.every(a=>a.every(Boolean))){const z=high.status==='open'?'notFixed':high.status;st[z]=(st[z]??0)+1;console.log(JSON.stringify({id,mid,status:z}));continue;}
 const y=U[1](x,w,high.fixed,rev);st[y.status]=(st[y.status]??0)+1;st.words=(st.words??0)+y.pack.length;
 console.log(JSON.stringify({id,mid,...y,fixed:high.fixed},(_,v)=>typeof v==='bigint'?String(v):v));
}
console.log(JSON.stringify({summary:st}));
