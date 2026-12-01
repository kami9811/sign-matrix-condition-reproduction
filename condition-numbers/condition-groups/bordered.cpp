// Numerical search among sign constructions on two regular abelian orbits
// and up to two fixed points. Only explicit witnesses are used as bounds.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>
using Word=unsigned;
struct Interval{double lo,hi;int signs;};
struct Fourier{Word mask;std::array<double,16> power;};
double pi=acos(-1.);
struct Abelian{
 int m=1;std::vector<int> rad;
 int add(int a,int b)const{int sum=0,base=1;for(int r:rad){sum+=base*((a%r+b%r)%r);base*=r;a/=r;b/=r;}return sum;}
 Abelian(std::vector<int> r):rad(r){for(int n:r)m*=n;}
 double character(int k,int x)const{double t=0;for(int r:rad){t+=double((k%r)*(x%r))/r;k/=r;x/=r;}return t;}
};
Interval constant(int m,int f,int sa,int sb,int bits){
 double x[4][4]{},g[4][4]{};
 int t=f+2,id=0;auto sign=[&](){return double(bits>>(id++)&1?-1:1);};
 for(int i=0;i<f;i++)for(int j=0;j<f;j++)x[i][j]=sign();
 for(int i=0;i<f;i++)for(int j=f;j<t;j++)x[i][j]=sqrt(double(m))*sign();
 for(int i=f;i<t;i++)for(int j=0;j<f;j++)x[i][j]=sqrt(double(m))*sign();
 x[f][f]=x[f+1][f+1]=sa;x[f][f+1]=sb;x[f+1][f]=-sb;
 for(int i=0;i<t;i++)for(int j=0;j<t;j++)for(int k=0;k<t;k++)g[i][j]+=x[i][k]*x[j][k];
 for(int iter=0;iter<36;iter++){
   int a=0,b=1;
   for(int i=0;i<t;i++)for(int j=i+1;j<t;j++)if(std::abs(g[i][j])>std::abs(g[a][b])){a=i;b=j;}
   if(std::abs(g[a][b])<1e-12)break;
   double v=g[a][b],z=(g[b][b]-g[a][a])/(2*v),rot=std::copysign(1.,z)/(std::abs(z)+sqrt(1+z*z));
   double cs=1/sqrt(1+rot*rot),sn=cs*rot;
   for(int j=0;j<t;j++)if(j!=a&&j!=b){double u=g[j][a],w=g[j][b];
      g[a][j]=g[j][a]=cs*u-sn*w;g[b][j]=g[j][b]=sn*u+cs*w;}
   g[a][a]-=rot*v;g[b][b]+=rot*v;g[a][b]=g[b][a]=0;
 }
 double lo=g[0][0],hi=lo;for(int i=1;i<t;i++){lo=std::min(lo,g[i][i]);hi=std::max(hi,g[i][i]);}
 return {lo,hi,bits};
}
void search(std::vector<int> rad,int f){
 Abelian gp(rad);int m=gp.m,n=2*m+f;
 std::vector<Fourier> words[9];
 std::array<std::array<std::complex<double>,16>,16> ch{};
 for(int k=0;k<m;k++)for(int x=0;x<m;x++)ch[k][x]=std::polar(1.,2*pi*gp.character(k,x));
 for(Word w=0;w<(1u<<m);w++){
   int wt=__builtin_popcount(w);if(2*wt>m)continue;bool best=true;
   for(int d=1;d<m&&best;d++){Word tr=0;for(int x=0;x<m;x++)if(w>>x&1)tr|=1u<<gp.add(x,d);if(tr<w)best=false;}
   if(!best)continue;
   Fourier B{w,{}};
   for(int k=1;k<m;k++){
     std::complex<double> z=0;for(int j=0;j<m;j++)if(w>>j&1)z-=2.*ch[k][j];
     B.power[k]=std::norm(z);
   }
   words[wt].push_back(B);
 }
 double best=10000;Word wa=0,wb=0;int wborders=0;
 for(int a=0;2*a<=m;a++)for(int b=a;2*b<=m;b++){
   std::vector<Interval> q;
   for(int bits=0;bits<(1<<(f*f+4*f));bits++){
     auto v=constant(m,f,m-2*a,m-2*b,bits);
     if(v.lo<1e-7||v.hi>best*v.lo)continue;
     bool dominated=false;for(auto p:q)if(p.lo>=v.lo-1e-9&&p.hi<=v.hi+1e-9)dominated=true;
     if(dominated)continue;
     q.erase(std::remove_if(q.begin(),q.end(),[&](Interval p){return v.lo>=p.lo&&v.hi<=p.hi;}),q.end());
     q.push_back(v);
   }
   if(q.empty())continue;
   for(auto &p:words[a])for(auto &r:words[b]){
     double lo=1e9,hi=0;
     for(int k=1;k<m;k++){double z=p.power[k]+r.power[k];lo=std::min(lo,z);hi=std::max(hi,z);}
     for(auto v:q){
       double l=std::min(lo,v.lo),h=std::max(hi,v.hi);
       if(l>1e-7&&h<(best-1e-8)*l){best=h/l;wa=p.mask;wb=r.mask;wborders=v.signs;}
     }
   }
 }
 std::cout<<"n "<<n<<" f "<<f<<" group";for(int x:rad)std::cout<<" "<<x;
 std::cout<<" kappa "<<std::setprecision(12)<<sqrt(best)<<" masks "<<wa<<" "<<wb<<" border "<<wborders<<std::endl;
}
int main(){
 for(int n:{17,18,19,21,22,23,25,26,27,29,30})for(int f=n%2;f<=2;f+=2){
  int m=(n-f)/2;search({m},f);
  if(m==8){search({4,2},f);search({2,2,2},f);}
  if(m==9)search({3,3},f);
  if(m==12)search({6,2},f);
 }
 return 0;
}
