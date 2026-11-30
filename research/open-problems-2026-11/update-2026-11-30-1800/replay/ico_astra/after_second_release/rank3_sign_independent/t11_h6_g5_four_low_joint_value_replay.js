#!/usr/bin/env node
'use strict';
const fs=require('fs'),path=require('path'),args=process.argv.slice(2),[r,k,chart,mod,shard,receipt]=args.filter(x=>!x.startsWith('--')),rev=args.includes('--reverse'),rp=args.includes('--replay'),anti=args.includes('--antionly'),
 d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),
 jl=f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/).filter(Boolean).map(JSON.parse),read=f=>fs.readFileSync(path.join(__dirname,f),'utf8'),
 key=x=>[x.T.join(),JSON.stringify(x.B),x.D.join(),x.mode.join()].join(';'),T=jl(chart).filter(x=>x.T).filter(x=>!anti||x.actualLine.filter(a=>a.length===2).length===2).filter((_,i)=>i%Number(mod??1)===Number(shard??0)),
 R=rp?new Map(jl(receipt).filter(x=>x.id&&x.status!=='open').map(x=>[x.id,x])):new Map(),
 U=new Function('load','REVERSE',read('t11_hidden_q7_strict.js')+read('t11_h6_g5_four_low_joint_value.js')+'\nreturn jointG5Four;')(()=>[V,F,Q,K],rev);
const st={};for(const x of rev?T.slice().reverse():T){
 const id=key(x);if(rp&&!R.has(id))continue;
 const v=U(x,null,null,rev,R.get(id)),z=typeof v==='string'?{status:v}:v;
 if(rp&&['shapeGammaZero','highMissingFacet','lowMissingFacet'].includes(v.status)&&R.get(id).status===v.status)z.status='PASS';
 st[z.status]=(st[z.status]??0)+1;console.log(JSON.stringify({m:x.m,T:x.T,id,...z},(_,v)=>typeof v==='bigint'?String(v):v));
}
console.log(JSON.stringify({summary:st}));
