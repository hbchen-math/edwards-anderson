#include "solver.hpp"
#include <random>
#include <string>
#include <chrono>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <omp.h>
using namespace std;
constexpr I SCALE=I(1)<<40;
// A master plane supplies the independent Gaussian arrays for all noise masks.
static uint64_t mix(uint64_t z) {
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return z^(z>>31);
}
struct Plane {
  int L;
  FreeSquare f;
  vector<int> original,trial,eta;
  vector<double> a,b;
  vector<I> c;
  vector<int> support;
  Plane(int side):L(side),f(L),eta(f.n),a(f.m),b(f.m),c(f.m),support(f.m) {
    auto inside=[&](int v,int r){
      int x=v%L,y=v/L,t=(L-r)/2;
      return x>=t && x<t+r && y>=t && y<t+r;
    };
    for(int i=0;i<f.m;i++){
      auto [u,v]=f.bonds[i];
      for(int k:{2,4}) if(inside(u,L/k) && inside(v,L/k))support[i]=k;
    }
  }
  // Returns the signed sum, total perimeter, and directional crossing counts.
  void measure(ostream& o,int r,int x,int y){
    int s=0,h=0,v=0;
    for(int j=y;j<y+r;j++)for(int i=x;i<x+r;i++){
      int z=i+L*j;
      s+=eta[z];
      if(i>x)h+=eta[z]!=eta[z-1];
      if(j>y)v+=eta[z]!=eta[z-L];
    }
    o<<','<<abs(s)<<','<<h+v;
  }
  void run(int id,ostream& o) {
    mt19937_64 engine(mix(0x18ca6f17a1b34571ULL+(uint64_t(L)<<32)+id));
    normal_distribution<double> gauss;
    for(int i=0;i<f.m;i++){
      a[i]=gauss(engine);b[i]=gauss(engine);
      c[i]=llround(SCALE*a[i]);
    }
    auto h=f.solve(c,original);
    // mask +q rotates both-endpoints-inside bonds, -q the complementary set.
    auto evaluate=[&](int j,double p,int mask=0){
      double rho=1-p,s=sqrt(p*(2-p));
      for(int i=0;i<f.m;i++) {
        bool noisy=mask==0 || (mask>0 ? support[i]>=mask : support[i]<-mask);
        c[i]=llround(SCALE*(noisy ? rho*a[i]+s*b[i]:a[i]));
      }
      auto newScore=f.solve(c,trial);
      for(int v=0;v<f.n;v++)eta[v]=original[v]*trial[v];
      o<<L<<','<<id<<','<<j<<','<<setprecision(16)<<p<<','<<mask<<','<<h<<','<<newScore;
      measure(o,L,0,0);
      for(int k:{2,4}){
        int r=L/k,t=(L-r)/2;
        measure(o,r,t,t);
        measure(o,r,0,0);
        measure(o,r,L-r,0);
        measure(o,r,0,L-r);
        measure(o,r,L-r,L-r);
      }
      o<<'\n';
    };
    double q=pow(L,-1.85),t=pow(L/2,-1.85),u=pow(L/4,-1.85);
    evaluate(0,.4*q); evaluate(1,.7*q); evaluate(2,q);
    evaluate(3,1.5*q); evaluate(4,.12/L);
    evaluate(5,.35*t); evaluate(6,.7*t); evaluate(7,1.4*t);
    evaluate(8,.7*u);
    evaluate(9,.7*t,2); evaluate(10,.7*t,-2);
    evaluate(11,.7*u,4); evaluate(12,.7*u,-4);
  }
};
int main(int argc,char **argv) {
  if(argc<6){cerr<<"sample L first count threads output.csv\n";return 1;}
  int L=stoi(argv[1]),first=stoi(argv[2]),count=stoi(argv[3]),threads=stoi(argv[4]);
  check(L%4==0 && L>=8,"side");
  ofstream out(argv[5]);out.exceptions(ios::badbit|ios::failbit);
  out<<"L,id,j,p,mask,score0,score1";
  for(auto s:{"full","c2","nw2","ne2","sw2","se2","c4","nw4","ne4","sw4","se4"})out<<",a_"<<s<<",b_"<<s;
  out<<'\n';
  vector<string> rows(count);
  auto clock0=chrono::steady_clock::now();
  #pragma omp parallel num_threads(threads)
  {
    Plane plane(L);
    #pragma omp for schedule(dynamic,1)
    for(int i=0;i<count;i++) {
      ostringstream buffer;
      try{plane.run(i+first,buffer);}
      catch(const exception& e) {
        cerr<<"Solver rejected L="<<L<<" sample "<<(i+first)<<": "<<e.what()<<'\n';abort();
      }
      rows[i]=buffer.str();
    }
  }
  for(auto &s:rows)out<<s;
  out.close();
  cerr<<"side "<<L<<", first "<<first<<", planes "<<count<<", seconds "<<chrono::duration<double>(chrono::steady_clock::now()-clock0).count()<<endl;
}
