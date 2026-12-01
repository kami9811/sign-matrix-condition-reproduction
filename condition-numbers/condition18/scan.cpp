#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

constexpr int lim=12;
using Vec=std::array<int,lim>;
using Matrix=std::array<Vec,lim>;
using Floats=std::array<std::array<double,lim>,lim>;
using I=__int128;

Matrix gram(const std::string& graph,int n) {
    if (graph.size()!=1+std::size_t(((n-1)*(n-2)/2+5)/6) || graph[0]!=62+n)
        throw std::runtime_error("incorrect rooted graph6 order");
    Matrix g{};
    for (int i=0;i<n;++i) { g[i][i]=9; if (i) g[i][0]=g[0][i]=1; }
    int k=0;
    for (int j=2;j<n;++j)
        for (int i=1;i<j;++i,++k) {
            const int edge=((graph[1+k/6]-63)>>(5-k%6))&1;
            g[i][j]=g[j][i]=edge?-1:1;
        }
    return g;
}

std::pair<Vec,Vec> propose(const Matrix& g,int n) {
    Floats a{}, q{};
    for (int i=0;i<n;++i) {
        q[i][i]=1;
        for (int j=0;j<n;++j) a[i][j]=g[i][j];
    }
    for (int sweep=0;sweep<12;++sweep) {
        bool changed=false;
        for (int i=0;i<n;++i)
            for (int j=i+1;j<n;++j) {
                if (std::abs(a[i][j])<1e-11) continue;
                changed=true;
                const double tau=(a[j][j]-a[i][i])/(2*a[i][j]);
                const double t=std::copysign(1.0,tau)/(std::abs(tau)+std::hypot(1.0,tau));
                const double c=1/std::sqrt(1+t*t),s=c*t;
                a[i][i]-=t*a[i][j];
                a[j][j]+=t*a[i][j];
                a[i][j]=a[j][i]=0;
                for (int k=0;k<n;++k) {
                    if (k!=i && k!=j) {
                        const double x=a[k][i],y=a[k][j];
                        a[k][i]=a[i][k]=c*x-s*y;
                        a[k][j]=a[j][k]=s*x+c*y;
                    }
                    const double x=q[k][i],y=q[k][j];
                    q[k][i]=c*x-s*y;
                    q[k][j]=s*x+c*y;
                }
            }
        if (!changed) break;
    }
    int lo=0,hi=0;
    for(int i=1;i<n;++i) {
        if(a[i][i]<a[lo][lo]) lo=i;
        if(a[i][i]>a[hi][hi]) hi=i;
    }
    Vec low{}, high{};
    for(int i=0;i<n;++i) {
        low[i]=int(std::lround(1000000*q[i][lo]));
        high[i]=int(std::lround(1000000*q[i][hi]));
    }
    return {low,high};
}

std::pair<I,I> rayleigh(const Matrix& g,const Vec& v,int n) {
    I product=0,norm=0;
    for (int i=0;i<n;++i) {
        norm+=I(v[i])*v[i];
        for (int j=0;j<n;++j) product+=I(v[i])*g[i][j]*v[j];
    }
    if (norm<=0) throw std::runtime_error("zero witness");
    return {product,norm};
}

int main(int argc,char**argv) {
    if (argc!=2) throw std::runtime_error("expected full core order");
    const int n=std::stoi(argv[1]);
    if (n<2 || n>lim) throw std::runtime_error("out of range");
    std::int64_t tested=0,nonpositive=0,ratio=0,kept=0;
    std::string graph;
    while (std::cin>>graph) {
        const auto g=gram(graph,n);
        const auto [low,high]=propose(g,n);
        const auto [a,b]=rayleigh(g,low,n);
        const auto [c,d]=rayleigh(g,high,n);
        ++tested;
        if (a<=0) { ++nonpositive; continue; }
        if (8*c*b>17*a*d) { ++ratio; continue; }
        ++kept;
        std::cout<<graph<<'\n';
    }
    std::cerr<<n<<" tested "<<tested<<", nonpositive "<<nonpositive
             <<", ratio "<<ratio<<", retained "<<kept<<'\n';
}
