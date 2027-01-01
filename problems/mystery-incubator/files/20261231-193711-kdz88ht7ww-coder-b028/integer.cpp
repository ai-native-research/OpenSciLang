#include <cstdio>
#include <array>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdlib>
using namespace std;
using I=long long;
constexpr int N=64;
struct V{I x,y;
 I dot(V w)const{return x*w.x+y*w.y;}
};
using H=array<I,N>;
H state[5410];
V d[N];
int g[4][2][132][132][2];
I cap,rad;
V wind(int t,int z,int x,int y){
 assert(x>=0&&y>=0&&x<393000&&y<393000);
 int h=(3256+t)/3600,a=x%3000,b=y%3000,c=(3256+t)%3600;
 auto comp=[&](int k){
 auto p=[&](int r){
 auto &w=g[r][z];
 auto row=[&](int j){return I(w[j][x/3000][k])*(3000-a)+I(w[j][x/3000+1][k])*a;};
 return row(y/3000)*(3000-b)+row(y/3000+1)*b;};
 return (p(h)*(3600-c)+p(h+1)*c)/32400000000LL;};
 return {comp(0),comp(1)};
}
H disk(V a){
 H b;
 for(int k=0;k<N;k++)b[k]=(d[k].dot(a)*10000000+rad*1000001);
 return b;
}
// support in units of 1e-7 m times integer normal
void sweep(int t,int u,int s,const H* add=nullptr){
 H b=state[t],q;
 q.fill(-8000000000000000000LL);
 if(add)q=*add;
 int dt=abs(t-u),L=23*dt,sign=u>t?1:-1;
 assert(s%2==0&&s+2*L<3000&&dt<=30);
 auto edge=[&](int k){return int(b[k]/(10000000LL*1000000*s));};
 for(int i=-edge(32)-1;i<=edge(0)+1;i++)
 for(int j=-edge(48)-1;j<=edge(16)+1;j++){
 int x=i*s,y=j*s,X=x+s+L,Y=y+s+L;
 H p;int k=0;
 for(;k<N;k++){
 auto [a,c]=d[k];
 I high=a*(x+(a>0?s:0))+c*(y+(c>0?s:0));
 if((high-s*(abs(a)+abs(c)))*10000000>b[k])break;
 p[k]=min(b[k],high*10000000);
 }
 if(k<N)continue;
 V w[72];int n=0;
 for(int r:{t,u,344,3944})if(r>=min(t,u)&&r<=max(t,u))
 for(int l:{x-L,X,3000*((x-L)/3000+1)})if(l<=X)
 for(int m:{y-L,Y,3000*((y-L)/3000+1)})if(m<=Y)
 for(int z:{0,1})w[n++]=wind(r,z,l,m);
 for(k=0;k<N;k++){
 if(p[k]+L*10000010000000LL<=q[k])continue;
 I v=-1000000000000LL;
 for(int l=0;l<n;l++)v=max(v,sign*d[k].dot(w[l]));
 q[k]=max(q[k],p[k]+dt*(1002*v+cap*1000001));
 }
 }
 for(int k=0;k<N;k++){
 if(q[k]<-5000000000000000000LL){puts("no boxes");exit(0);}
 state[u][k]=min(state[u][k],q[k]);
 }
 for(int k=0;k<N/2;k++)if(state[u][k]+state[u][k+32]<0){
 printf("empty %d k=%d supports %lld %lld\n",u,k,state[u][k],state[u][k+32]);exit(0);}
}
int main(int argc,char**argv){
 assert(argc==5);
 assert(argc==5); int v=atoi(argv[1]),dt=atoi(argv[2]),s=atoi(argv[3]),r=atoi(argv[4]);
 assert(v>=0&&v<=5000&&r>=3000&&r<=5000&&dt>0&&4914%dt==0&&s>0&&s<=750);
 FILE*f=fopen("wind.bin","rb");assert(f&&fread(g,sizeof g,1,f)==1);
 for(int k=0;k<32;k++){
 double a=k*acos(-1.)/32;
 I x=llround(1e6*cos(a)),y=llround(1e6*sin(a));
 assert(x*x+y*y<=1000001LL*1000001);
 d[k]={x,y};d[k+32]={-x,-y};
 }
 assert(d[0].x==1000000&&d[16].y==1000000);
 cap=10052LL*v+540000;
 rad=10052000LL*r+10000000;
 printf("v=%d dt=%d s=%d r=%d cap=%lld rad=%lld\n",v,dt,s,r,cap,rad);
 for(auto &b:state)b.fill(5000000000000000000LL);
 H A=disk({195085,196612}),B=disk({229782,137413});
 state[0]=A;state[5409]=B;
 for(int t=0;t<258;t+=dt)sweep(t,min(258,t+dt),s,&A);
 for(int t=5409;t>5172;t-=dt)sweep(t,max(5172,t-dt),s,&B);
 for(int it=0;it<8;it++){
 printf("pass %d\n",it);fflush(stdout);
 int a=it%2?5172:258,b=5430-a,h=it%2?-dt:dt;
 for(int t=a;t!=b;t+=h)sweep(t,t+h,it<2?750:s);
 }
 puts("unknown");
}
