// Search sign matrices with one border and four independent group-circulant blocks.
#define main paired_search_main
#include "bordered.cpp"
#undef main
#include <random>
using Z=std::complex<double>;
struct W{
  Word mask;
  std::array<Z,16> ft{};
  std::array<double,16> pw{};
  std::vector<Word> translates;
};
struct B3 {double l,h;};
B3 quotient(int m,int a,int b,int c,int d){
 double q[3][3]={{1,sqrt(double(m)),sqrt(double(m))},{sqrt(double(m)),double(a),double(b)},{sqrt(double(m)),double(c),double(d)}};
 double g[3][3]{};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)g[i][j]+=q[i][k]*q[j][k];
 double mean=(g[0][0]+g[1][1]+g[2][2])/3;
 for(int i=0;i<3;i++)g[i][i]-=mean;
 double ss=0;for(auto &r:g)for(double z:r)ss+=z*z;
 double p=sqrt(ss/6);
 if(!p)return {mean,mean};
 double det=g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[1][2])-g[0][1]*(g[0][1]*g[2][2]-g[1][2]*g[0][2])+g[0][2]*(g[0][1]*g[1][2]-g[1][1]*g[0][2]);
 double phi=acos(std::clamp(det/(2*p*p*p),-1.,1.))/3;
 return {mean+2*p*cos(phi+2*pi/3),mean+2*p*cos(phi)};
}
struct Pilot{
 Abelian gp;int m;std::vector<W> all;
 std::vector<Word> bins[16];std::vector<int> freqs;
 double best;std::array<Word,4> res{};long long tested=0;
 std::mt19937_64 rng{832041};
 Pilot(std::vector<int> rad,double cutoff):gp(rad),m(gp.m),all(1<<m),best(cutoff*cutoff){
   for(int k=1;k<m;k++){
     int neg=0,base=1,x=k;for(int r:rad){neg+=base*((r-x%r)%r);x/=r;base*=r;}
     if(k<=neg)freqs.push_back(k);
   }
   for(Word mask=0;mask<(1u<<m);mask++){
    W &w=all[mask];w.mask=mask;
    for(int k:freqs){
      for(int x=0;x<m;x++)if(mask>>x&1)w.ft[k]-=2.*std::polar(1.,2*pi*gp.character(k,x));
      w.pw[k]=std::norm(w.ft[k]);
    }
    for(int s=0;s<m;s++){
      Word g=0;for(int x=0;x<m;x++)if(mask>>x&1)g|=1u<<gp.add(s,x);
      w.translates.push_back(g);
    }
    std::sort(w.translates.begin(),w.translates.end());
    w.translates.erase(std::unique(w.translates.begin(),w.translates.end()),w.translates.end());
    if(w.translates.front()==mask)bins[__builtin_popcount(mask)].push_back(mask);
   }
 }
 bool pair(const W &u,const W &v,double low,double high){
   for(int k:freqs){double e=u.pw[k]+v.pw[k];if(e<low-1e-7||e>high+1e-7)return false;}
   return true;
 }
 void evaluate(Word wa,Word wb,Word wc,Word wd,B3 q){
    auto &a=all[wa],&b=all[wb],&c=all[wc],&d=all[wd];
    ++tested;
    for(int k:freqs){
       double aa=a.pw[k]+b.pw[k],bb=c.pw[k]+d.pw[k];
       Z cross=a.ft[k]*std::conj(c.ft[k])+b.ft[k]*std::conj(d.ft[k]);
       double delta=sqrt((aa-bb)*(aa-bb)+4.*std::norm(cross));
       q.l=std::min(q.l,(aa+bb-delta)/2);q.h=std::max(q.h,(aa+bb+delta)/2);
       if(q.l<1e-7||q.h>=(best-1e-8)*q.l)return;
    }
    best=q.h/q.l;res={wa,wb,wc,wd};
    std::cout<<"improved n "<<2*m+1<<" group";for(int v:gp.rad)std::cout<<" "<<v;
    std::cout<<" kappa "<<std::setprecision(13)<<sqrt(best)<<" masks";
    for(Word v:res)std::cout<<" "<<v;
    std::cout<<std::endl;
 }
 void run(long long budget){
    struct Combo{int a,b,c,d;B3 q;};std::vector<Combo> cases;
    for(int a=0;a<=m;a++)for(int b=0;b<=m;b++)for(int c=b;c<=m;c++)for(int d=a;d<=m;d++){
      if(a>b||a>c)continue; // permute the two regular rows/columns and transpose
      auto q=quotient(m,m-2*a,m-2*b,m-2*c,m-2*d);
      if(q.l>1e-9&&q.h<q.l*best+1e-7)cases.push_back({a,b,c,d,q});
    }
    for(auto cs:cases){
      auto [a,b,c,d,q]=cs;if(q.h>=best*q.l)continue;
      double lo=q.h/best,hi=q.l*best;
      auto edges=[&](int wx,int wy){
         std::vector<std::vector<int>> adjacency(bins[wx].size());
         for(size_t i=0;i<bins[wx].size();i++)for(size_t j=0;j<bins[wy].size();j++)
          if(pair(all[bins[wx][i]],all[bins[wy][j]],lo,hi))adjacency[i].push_back(static_cast<int>(j));
         return adjacency;
      };
      auto ab=edges(a,b),ac=edges(a,c),bd=edges(b,d),cd=edges(c,d);
      for(size_t ia=0;ia<ab.size();ia++)for(int ib:ab[ia])for(int ic:ac[ia]){
         auto &v=bd[ib],&w=cd[ic];
         size_t iv=0,iw=0;
         while(iv<v.size()&&iw<w.size()){
           if(v[iv]<w[iw]){++iv;continue;}
           if(v[iv]>w[iw]){++iw;continue;}
           int id=v[iv++];++iw;
           for(Word u:all[bins[d][id]].translates)evaluate(bins[a][ia],bins[b][ib],bins[c][ic],u,q);
         }
      }
    }
    std::cout<<"tested n "<<2*m+1<<" weights "<<cases.size()<<" spectra "<<tested<<std::endl;
 }
};
int main(){
 for(auto r:std::vector<std::vector<int>>{{8},{4,2},{2,2,2},{9},{3,3},{10},{11},{12},{6,2},{13},{14}}){
   int m=1;for(int x:r)m*=x;double cuts[]={1.700931,1.662878,1.614466,1.702110,1.428870,1.581140,1.666940};
   Pilot p(r,cuts[m-8]);p.run(m<=11?0:300000);
 }
}
