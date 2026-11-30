#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),args=process.argv.slice(2),[p,k,g,h,chart,mod,shard,saved]=args.filter(x=>!x.startsWith("--"));
if(!p||!k||!g||!h||!chart)throw Error("RAW K6 groups.json words.jsonl chart.json [mod] [shard] [saved] [--reverse] [--replay]");
const R=JSON.parse(fs.readFileSync(p)),K=JSON.parse(fs.readFileSync(k)),F=R.facets,Q=R.vertices.map((_,j)=>F.flatMap((f,i)=>f.includes(j)?[i]:[])),V=[R.vertices,F,Q,K.edge];
const read=t=>fs.readFileSync(path.join(__dirname,t),"utf8"),rev=args.includes("--reverse"),replay=args.includes("--replay");
const z=new Function("load","REVERSE",read("t11_hidden_q7_strict.js")+read("t11_g7_k23_repeat_value_exact.js")+"\nreturn positiveJointFiveRepeat;")(()=>V,rev);
const key=x=>[x.whole??x.m,x.repeat.join(),x.T?.join()??""].join(";");
const B=new Map(JSON.parse(fs.readFileSync(g)).GG.map(x=>[key(x),x])),P=new Map(JSON.parse(fs.readFileSync(h)).map(x=>[key(x),x.P]));
const all=JSON.parse(fs.readFileSync(chart));

const H=fs.readdirSync(path.dirname(chart)).filter(x=>/^t11_g7_k23_repeat2_value90_shard/.test(x));
const clues=H.flatMap(x=>fs.readFileSync(path.join(path.dirname(chart),x),"utf8").trim().split("\n").flatMap(l=>{
 try{const q=JSON.parse(l);return q.cid===undefined?[]:[q];}catch{return [];}
}));
const checked=new Set(clues.map(x=>x.cid)),r0=clues.filter(q=>q.status==="scaleOrRawZero"&&q.certificate.every(y=>y.every(([i])=>i<193)));
let n=0,j=0;
for(const x of all.filter(x=>!checked.has(x.cid))){
 const G=B.get([x.m,x.repeat.join(),""].join(";")),S=P.get(key(x));n++;
 const Q=r0.slice().sort((a,b)=>Number(all[b.cid].T.join()===x.T.join())-Number(all[a.cid].T.join()===x.T.join()));
 for(const y of Q){
  try{
   if(z(x,G,S,false,y)!=="PASS")throw Error("bad replay");
   j++;console.log(JSON.stringify({...y,cid:x.cid,reuseCid:y.cid}));break;
  }catch{}
 }
}
console.log(JSON.stringify({summary:{n,j,clues:r0.length}}));