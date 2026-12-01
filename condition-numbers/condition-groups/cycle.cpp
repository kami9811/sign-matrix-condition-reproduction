#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
// Floating-point discovery only. Matrix certificates use integer Gram matrices.
using Bits=unsigned long long;
double pi=acos(-1.);
struct Search{
    int n;
    bool twist;
    Bits all;
    std::vector<std::vector<double>> cs,sn;
    double best;Bits witness=0;
    Search(int nn,bool t,double limit):n(nn),twist(t),all((1ULL<<n)-1),
      cs(1+n/2,std::vector<double>(n)),sn(cs),best(limit*limit){
        for(int k=0;k<=n/2;k++)for(int j=0;j<n;j++){
            double a=pi*(2*k+twist)*j/n;cs[k][j]=cos(a);sn[k][j]=sin(a);}
    }
    void check(Bits w){
        // anti-periodic signs extended to a length-2n cyclic word
        Bits next=w;bool least=true;
        for(int i=1;i<n;i++){
            next=((next<<1)&all)|((next>>(n-1))^twist);
            if(next<w||(twist&&(all^next)<w)){least=false;break;}
        }
        if(!least)return;
        double lo=1e9,hi=0;
        if(!twist)lo=hi=std::pow(n-2*__builtin_popcountll(w),2);
        for(int k=twist?0:1;k<(n+1+!twist)/2;k++){
            double a=0,b=0;
            if(twist){for(int i=0;i<n;i++){double sign=(w>>i&1)?-1:1;a+=sign*cs[k][i];b+=sign*sn[k][i];}}
            else{for(Bits y=w;y;y&=y-1){int i=__builtin_ctzll(y);a-=2*cs[k][i];b-=2*sn[k][i];}}
            double p=a*a+b*b;lo=std::min(lo,p);hi=std::max(hi,p);if(lo<1e-7||hi>=lo*best-1e-7)return;
        }
        best=hi/lo;witness=w;
    }
    void run(){
        if(twist){
            // Every signed rotation orbit has a representative with a zero
            // high bit and at least the first high run of zeros of its orbit.
            for(Bits w=0;w<1ULL<<(n-1);w++)check(w);
        }else{
            for(int k=1;2*k<n;k++){
                double z=double(n-2*k)*(n-2*k);
                if(z*best<n||z>n*best)continue;
                for(Bits x=(1ULL<<k)-1;x<=all;){check(x);Bits v=x&-x,u=x+v;x=u+(((u^x)/v)>>2);}
            }
        }
        std::cout<<n<<" twist "<<twist<<" best/cutoff "<<std::setprecision(13)<<sqrt(best)<<" witness "<<witness<<std::endl;
    }
};
int main(int argc,char**argv){int n=atoi(argv[1]);Search s(n,atoi(argv[2]),atof(argv[3]));s.run();}
