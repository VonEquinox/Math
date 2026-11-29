#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
using namespace std;using B=array<int,7>;using I7=B;using I21=array<int,21>;using I35=array<int,35>;using U64=uint64_t;using L=long long;
struct Row{B c{};I7 S{};I21 P{};I35 T{};int type;};
extern vector<Row>rr;extern vector<int>fam[7],rootG,selected;extern int tc[35][3],te[35][3],edgeP[21][2];extern I7 cnt,dT;extern I21 coT;extern int k,h,T,P,b,z,TT[35],ff[35][4],tabY;extern bool got;extern string name;extern L leaf,matched,oriented,validX,orient;extern long long semivalid,parpass;extern U64 g[35];extern vector<pair<U64,U64>>tab;extern vector<int>zz,arow[7][35];extern vector<pair<int,int>>atom;extern vector<array<int,35>>trmap;
void init();void pre(const char*,const char*);void preAtoms();void tabulate(int);void setup();void add(int,int);bool recover();
namespace Joint{extern long long tot,filter3,spanpass,mitm;void prep();void run();}
