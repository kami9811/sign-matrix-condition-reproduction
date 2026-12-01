// Convolution by a real sign function on N semidirect C3. Numerical scout.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using Z=std::complex<double>;
using Mask=unsigned;
using Triple=std::array<Mask,3>;
using M3=std::array<std::array<Z,3>,3>;
const double PI=acos(-1.0);

std::pair<double,double> gram_extrema(const M3 &a){
    double diag[3],mean=0;
    Z e[3];
    for(int i=0;i<3;i++){
        diag[i]=0;e[i]=0;
        for(int k=0;k<3;k++){
            diag[i]+=std::norm(a[i][k]);
            e[i]+=a[i][k]*std::conj(a[(i+1)%3][k]);
        }
        mean+=diag[i]/3;
    }
    double p=0;
    for(int i=0;i<3;i++){diag[i]-=mean;p+=diag[i]*diag[i]+2*std::norm(e[i]);}
    p=sqrt(p/6);
    if(p<1e-10)return {mean,mean};
    double det=diag[0]*diag[1]*diag[2]+2*std::real(e[0]*e[1]*e[2]);
    for(int i=0;i<3;i++)det-=diag[(i+2)%3]*std::norm(e[i]);
    double phi=acos(std::clamp(det/(2*p*p*p),-1.,1.))/3.;
    return {mean+2*p*cos(phi+2*PI/3),mean+2*p*cos(phi)};
}
struct Group {
    int n,group; // 0: C7:C3; 1: C9:C3; 2: F3^2:C3 (Heisenberg)
    Z ft[512][9]{};
    int phi[9]{};
    std::vector<Mask> by[10],first[10];
    double best;
    Triple witness{};
    long long tried;
    int add(int a,int b)const{
        if(group<2)return (a+b)%n;
        return (a%3+b%3)%3+3*((a/3+b/3)%3);
    }
    Group(int kind):n(kind==0?7:9),group(kind) {
        for(int k=0;k<n;k++)phi[k]=kind==0?2*k%n:kind==1?4*k%n:(k%3)+3*((k%3+k/3)%3);
        for(Mask mask=0;mask<(1u<<n);mask++){
            int w=__builtin_popcount(mask);
            by[w].push_back(mask);
            bool canon=true;
            for(int a=1;a<n;a++){
                Mask image=0;for(int x=0;x<n;x++)if(mask>>x&1)image|=1u<<add(a,x);
                if(image<mask)canon=false;
            }
            if(canon)first[w].push_back(mask);
            for(int k=0;k<n;k++)for(int x=0;x<n;x++){
                double t=kind<2?double(k*x)/n:double(k%3*(x%3)+k/3*(x/3))/3;
                ft[mask][k]+=std::polar(1.,2*PI*t)*(mask>>x&1?-1.:1.);
            }
        }
    }
    void check(Triple ms) {
        double low=1e20,high=0;++tried;
        for(int k=0;k<n;k++){
            int f=k;
            bool skip=false;
            for(int j=0;j<3;j++){if(f<k)skip=true;f=phi[f];}
            if(skip)continue;
            M3 a;
            for(int i=0;i<3;i++){for(int j=0;j<3;j++)a[i][j]=ft[ms[(3+j-i)%3]][f];f=phi[f];}
            auto ex=gram_extrema(a);
            low=std::min(low,ex.first);high=std::max(high,ex.second);
            if(low<1e-8||high>=best*low-1e-8)return;
        }
        best=high/low;witness=ms;
    }
    void run(int k){
        best=1e6;tried=0;
        for(int a=0;a<=n;a++)for(int b=a;b<=n;b++){
            int c=k-a-b;
            if(c<a||c>n)continue;
            for(Mask i:first[a])for(Mask j:(group==0?first[b]:by[b]))for(Mask l:by[c])check({i,j,l});
        }
        std::cout<<group<<" n="<<3*n<<" k="<<k<<" checked="<<tried<<" kappa="<<std::setprecision(12)<<sqrt(best)<<" masks";
        for(auto m:witness)std::cout<<" "<<m;
        std::cout<<std::endl;
    }
};
int main(){
    Group a(0);for(int w:{7,8,9})a.run(w);
    for(int g:{1,2}){Group b(g);for(int w:{10,11})b.run(w);}
}
