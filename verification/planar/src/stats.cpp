// g++ -O3 -std=c++17 stats.cpp -o stats
#include <cstdio>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
#include <cassert>
#include <map>
using namespace std;
constexpr double levels[]={.25,.5,.75,1.,1.25,1.5,2.,3.,4.,10.,100.};
struct Measure {
  long long n=0;
  double all[17]{};
  void add(double m,double h,double v,double b,double q,double z){
    double penalty=(v>1?(v-1)*(v-1)/(v+1):0.);
    double d=(m>0)-penalty;
    double vals[]={m,m*m,double(m>0),h,h*h,v,v*v,b,b*b,d,d*d,q,q*q,z,z*z,penalty,h*h*h*h};
    for(int i=0;i<17;i++)all[i]+=vals[i];n++;
  }
};
int main(int argc,char**argv){
 map<pair<int,int>,array<Measure,11>> tables;
 for(int t=1;t<argc;t+=3){
    int r=atoi(argv[t]),w=atoi(argv[t+1]);auto& tab=tables[{r,w}];
    FILE* f=fopen(argv[t+2],"r"); assert(f);
    int j,x,y,a,b,m;
    while(fscanf(f," S%d%d%d%d%d%d",&j,&x,&y,&a,&b,&m)==6){
        vector<double> c(m);
        vector<vector<double>> ends(m);
        for(int i=0;i<m;i++){
            double g;int k,l;assert(fscanf(f," E%lf%d%lf%d",&g,&k,&c[i],&l)==4);
            ends[i].resize(l);for(double&z:ends[i])assert(fscanf(f,"%lf",&z)==1);
        }
        for(int l=0;l<11;l++){
           double cap=levels[l];
           int M=count_if(c.begin(),c.end(),[cap](double z){return z<=cap;});
           double h=0,v=0,q=0,bmax=0,hg=0;
           for(int i=0;i<m;i++)if(c[i]<=cap){
              int k=0;double r1=0,r2=0;
              for(double z:ends[i])if(z<=cap){
                 k++;r1+=exp(-z);r2+=1./(.1+z);
              }
              assert(k>0);
              h+=2./(M+k);
              v+=1./k;
              bmax+=1./max(M,k);
              q+=exp(-c[i])/r1;
              hg+=(1./(.1+c[i]))/r2;
           }
           auto gain=[&](double z){return double(M>0)-(z>1?(z-1)*(z-1)/(z+1):0.);};
           tab[l].add(M,h,v,bmax,gain(q),gain(hg));
        }
    }
    assert(feof(f));fclose(f);
 }
 printf("ambient window c samples M support raw max harmonic harmonic_fit directed exp inv se_harmonic se_directed incoming excess h2 h4 mse_rawM incoming2\n");
 for(auto& p:tables)for(int i=0;i<11;i++){
    auto& m=p.second[i];
    double* a=m.all; for(int j=0;j<17;j++)a[j]/=m.n;
    auto err=[&](int k){return sqrt((a[k+1]-a[k]*a[k])/(m.n-1));};
    printf("%d %d %.4g %lld",p.first.first,p.first.second,levels[i],m.n);
    for(double v:{a[0],a[2],a[0]*a[0]/a[1],a[7],a[3],a[3]*a[3]/a[4],a[9],a[11],a[13],err(3),err(9),a[5],a[15],a[4],a[16],a[1],a[6]})printf(" %.10g",v);
    printf("\n");
 }
}
