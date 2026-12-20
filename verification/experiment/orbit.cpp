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
// Compare homogeneous noise with noise doubled on a uniformly random cut.
struct Draw {
  int L;
  FreeSquare f;
  vector<int> origin,trial,eps;
  vector<double> a,b;
  vector<I> c;
  Draw(int side):L(side),f(L),eps(f.n),a(f.m),b(f.m),c(f.m) {}
  void run(int id,ostream& o) {
    mt19937_64 engine(mix(0x71ae62bc5303417bULL+(U(L)<<32)+id));
    normal_distribution<double> gauss;
    for(int i=0;i<f.m;i++){
      a[i]=gauss(engine); b[i]=gauss(engine);
      c[i]=llround(SCALE*a[i]);
    }
    for(int& e:eps) e=(engine()>>63) ? 1:-1;
    auto score=f.solve(c,origin);
    double p=.7*pow(L,-1.85);
    o<<L<<','<<id<<','<<setprecision(17)<<p<<','<<score;
    for(int h=0;h<2;h++){
      for(int i=0;i<f.m;i++){
        auto [u,v]=f.bonds[i];
        double q=h?p*(1-eps[u]*eps[v]):p;
        c[i]=llround(SCALE*((1-q)*a[i]+sqrt(q*(2-q))*b[i]));
      }
      f.solve(c,trial);
      int z=0;
      for(int v=0;v<f.n;v++)z+=origin[v]*trial[v];
      o<<','<<abs(z);
    }
    o<<'\n';
  }
};
int main(int argc,char **argv) {
  if(argc<6){cerr<<"orbit L first count threads output.csv\n";return 1;}
  int L=stoi(argv[1]),first=stoi(argv[2]),count=stoi(argv[3]),threads=stoi(argv[4]);
  check(L%8==0 && L>=8,"side");
  ofstream out(argv[5]);out.exceptions(ios::badbit|ios::failbit);
  out<<"L,id,p,base,homogeneous,cut\n";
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
