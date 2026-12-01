#include <cmath>
#include <iostream>
#include <vector>
#include <algorithm>
#include <limits>
#include <iomanip>
// Search translation designs on F_q^d. Any affinely spanning support can
// be normalized to contain 0 and the d standard basis vectors.
struct Search {
    int p,d,n;
    std::vector<int> fixed,rest,selected,dirs,best_pattern;
    int dot[32][32]{};
    double cs[5]{},sn[5]{},best=1000;
    long long tested=0;
    Search(int prime,int dim):p(prime),d(dim),n(1) {
        fixed.push_back(0);
        for(int i=0;i<d;++i){fixed.push_back(n);n*=p;}
        for(int i=0;i<n;++i){
            if(std::find(fixed.begin(),fixed.end(),i)==fixed.end())rest.push_back(i);
            int j=i;
            while(j&&j%p==0)j/=p;
            if(j%p==1)dirs.push_back(i);
        }
        for(int f:dirs)for(int x=0;x<n;++x){
            int a=f,b=x,sum=0;
            while(a||b){sum+=(a%p)*(b%p);a/=p;b/=p;}
            dot[f][x]=sum%p;
        }
        for(int i=0;i<p;++i){cs[i]=cos(2*acos(-1.0)*i/p);sn[i]=sin(2*acos(-1.0)*i/p);}
    }
    void check(){
        int k=static_cast<int>(selected.size());
        double low=(n-2*k)*(n-2*k),high=low;
        ++tested;
        for(int f:dirs){
            int bins[5]{};
            for(int x:selected)++bins[dot[f][x]];
            for(int mode=1;2*mode<p;++mode){
                double power;
                if(p==3){
                    int a=bins[0]-bins[2],b=bins[1]-bins[2];power=4*(a*a+b*b-a*b);
                }else{
                    double ax=0,ay=0;
                    for(int u=0;u<p;++u){ax+=bins[u]*cs[u*mode%p];ay+=bins[u]*sn[u*mode%p];}
                    power=4*(ax*ax+ay*ay);
                }
                low=std::min(low,power); high=std::max(high,power);
                if(low<1e-7||high>(best+1e-9)*low)return;
            }
        }
        if(high/low<best-1e-8){best=high/low;best_pattern=selected;}
    }
    void scan(int idx,int left){
        if(!left){check();return;}
        for(int j=idx;j+left<=static_cast<int>(rest.size());++j){
            selected.push_back(rest[j]);scan(j+1,left-1);selected.pop_back();}
    }
    void run(int k){
        best=1000;tested=0;selected=fixed;best_pattern.clear();
        scan(0,k-static_cast<int>(fixed.size()));
        std::cout<<"group "<<p<<"^"<<d<<" weight "<<k<<" checked "<<tested
                 <<" min kappa "<<std::setprecision(13)<<sqrt(best)<<" support";
        for(int x:best_pattern)std::cout<<" "<<x;
        std::cout<<"\n";
    }
};
int main(){
    Search f3(3,3),f5(5,2);
    f3.run(10);f3.run(11);f5.run(9);f5.run(10);
}
