#include "solver.hpp"
#include <random>
#include <string>
#include <chrono>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <omp.h>
using namespace std;
using U=uint64_t;
constexpr I SCALE=I(1)<<40;
static U mix(U z) {
  z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
  z=(z^(z>>27))*0x94d049bb133111ebULL;
  return z^(z>>31);
}
// Reuse each pair of arrays in sample.cpp, but now leave remote bonds untouched.
struct Draw {
  int L,r;
  FreeSquare f;
  vector<int> original,trial;
  vector<double> a,b;
  vector<I> c;
  vector<int> support,sites;
  Draw(int side):L(side),r(L/2),f(L),a(f.m),b(f.m),c(f.m),support(f.m) {
    auto inside=[&](int v,int h){
      int x=v%L,y=v/L,t=(L-r)/2;
      return x>=t-h && x<t+r+h && y>=t-h && y<t+r+h;
    };
    for(int i=0;i<f.m;i++){
      auto [u,v]=f.bonds[i];
      if(inside(u,0)&&inside(v,0))support[i]=2; // internal
      else if(!inside(u,r/4)&&!inside(v,r/4))support[i]=0; // remote
      else support[i]=1; // middle
    }
    for(int v=0;v<f.n;v++)if(inside(v,0))sites.push_back(v);
    check((int)sites.size()==r*r,"center");
  }
  void run(int id,ostream& o) {
    mt19937_64 engine(mix(0x18ca6f17a1b34571ULL+(U(L)<<32)+id));
    normal_distribution<double> gauss;
    for(int i=0;i<f.m;i++){
      a[i]=gauss(engine);b[i]=gauss(engine);
      c[i]=llround(SCALE*a[i]);
    }
    auto score=f.solve(c,original);
    double p=.7*pow(r,-1.85);
    double rho=1-p,s=sqrt(p*(2-p));
    for(int i=0;i<f.m;i++)c[i]=llround(SCALE*(support[i]==0?a[i]:rho*a[i]+s*b[i]));
    auto score2=f.solve(c,trial);
    int z=0;
    for(int v:sites)z+=original[v]*trial[v];
    o<<L<<','<<id<<','<<setprecision(17)<<p<<','<<score<<','<<score2<<','<<abs(z);
    o<<'\n';
  }
};
int main(int argc,char **argv) {
  if(argc<6){cerr<<"collar L first count threads output.csv\n";return 1;}
  int L=stoi(argv[1]),first=stoi(argv[2]),count=stoi(argv[3]),threads=stoi(argv[4]);
  check(L%8==0 && L>=16,"side");
  ofstream out(argv[5]);out.exceptions(ios::badbit|ios::failbit);
  out<<"L,id,p,base,changed,total\n";
  vector<string> rows(count);
  auto clock0=chrono::steady_clock::now();
  #pragma omp parallel num_threads(threads)
  {
    Draw draw(L);
    #pragma omp for schedule(dynamic,1)
    for(int i=0;i<count;i++) {
      ostringstream buffer;
      try{draw.run(i+first,buffer);}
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
