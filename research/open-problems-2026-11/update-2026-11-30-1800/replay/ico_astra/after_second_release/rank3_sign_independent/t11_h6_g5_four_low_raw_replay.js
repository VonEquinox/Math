#!/usr/bin/env node
'use strict';
const fs=require("fs"),path=require("path"),[r,k,a,...flags]=process.argv.slice(2),rev=flags.includes("--reverse"),d=JSON.parse(fs.readFileSync(r)),K=JSON.parse(fs.readFileSync(k)).edge,F=d.facets,V=d.vertices,Q=V.map((_,j)=>F.flatMap((p,i)=>p.includes(j)?[i]:[])),D=JSON.parse(fs.readFileSync(a)),read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
new Function("load","REVERSE","Data",read("t11_hidden_q7_strict.js")+read("t11_h6_g5_four_low_raw.js")+"\ng5FourRawAtlas(Data,REVERSE);")(()=>[V,F,Q,K],rev,D);