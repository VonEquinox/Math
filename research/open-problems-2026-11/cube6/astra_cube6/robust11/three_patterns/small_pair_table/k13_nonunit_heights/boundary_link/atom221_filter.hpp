// Used only after checking each of 462 physical unit triple evaluations against this exact F3 functional.
namespace Atom221{
const int M=14348907;int H[15][35],Tstep[35][3][243],atomID[462],seed=0,upperN=0,startK[7];vector<unsigned char> dist;bool active=false;
int code0(array<int,35>const&v){int out=0;for(int i=14;i>=0;i--){int z=0;for(int j=0;j<35;j++)z+=H[i][j]*v[j];out=3*out+(z%3+3)%3;}return out;}
inline int dec(int z,int t){return Tstep[t][0][z%243]+Tstep[t][1][z/243%243]+Tstep[t][2][z/59049];}
bool can(int z,int rest){if(!active)return true;int m=rest+upperN;for(int v=0;v<3&&v<=upperN;v++)if(dist[((m-v)%3)*M+z]<=m-v)return true;return false;}
void prepare0(char const*basis,char const*path){ifstream f(basis);for(auto &r:H)for(int &x:r){f>>x;assert(f&&x>=0&&x<3);}int pow3[]={1,243,59049};for(int t=0;t<35;t++)for(int q=0;q<3;q++)for(int z=0;z<243;z++){int d=0,n=z,norm=1;for(int i=0;i<5;i++){d+=norm*((n%3-H[5*q+i][t]+3)%3);n/=3;norm*=3;}Tstep[t][q][z]=d*pow3[q];}ifstream s(path,ios::binary);dist.resize(3*M);s.read((char*)dist.data(),3*M);assert(s&&s.peek()==EOF&&dist[0]==0);
 for(int j=0;j<462;j++){auto b=cols[j],r=b;sort(r.begin(),r.end());bool a=r[6]==3&&r[5]==1||r[6]==2&&r[5]==2;int u=0;for(int i=0;i<7;i++)if(b[i])u|=1<<i;atomID[j]=-1;array<int,35>v{};for(int t=0;t<35;t++){int x=0;for(int i=0;i<7;i++)if(tr[t]>>i&1)x+=1-b[i];v[t]=(x==1)+(a&&tr[t]==u);if(a&&tr[t]==u)atomID[j]=t;}assert(code0(v)==0&&(!a||atomID[j]>=0));}}
void begin(){active=(CM==0&&CS==0);fill(startK,startK+7,0);if(!active)return;array<int,35>v;for(int j=0;j<35;j++)v[j]=-targetK-Tm[j];seed=code0(v);int a=0;for(int j:hi)if(*max_element(cols[j].begin(),cols[j].end())==5)a++;int Q=7*targetK-2*atoi(getenv("TARGET_M"))-4*a-3*(hi.size()-a)-2*int(zeros.size());assert(Q>=0);upperN=Q/2;}
}
