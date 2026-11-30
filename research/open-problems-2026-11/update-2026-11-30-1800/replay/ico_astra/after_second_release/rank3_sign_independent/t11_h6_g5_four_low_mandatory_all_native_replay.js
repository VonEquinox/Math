#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[r,k,raw,mod,shard]=args.filter(x=>!x.startsWith("--")),rev=args.includes("--reverse"),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 A=fs.readFileSync(raw,"utf8").trim().split(/\r?\n/).map(JSON.parse).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 read=f=>fs.readFileSync(path.join(__dirname,f),"utf8"),
 U=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_h6_g5_four_low_mandatory_all_native.js")+"\nreturn [g5FourAllNative,G0,S0];")(()=>[V,F,Q,K],rev);
const S={};for(const x of rev?A.slice().reverse():A){
 const u=U[0](x,rev);S[u.status]=(S[u.status]??0)+1;S.words=(S.words??0)+u.pack.length;
 const {m,T,D,B,mode}=x;
 console.log(JSON.stringify({m,T,D,B,mode,...u}));
 if(U[1].size>650){U[1].clear();U[2].clear();}
}
console.log(JSON.stringify({summary:S}));