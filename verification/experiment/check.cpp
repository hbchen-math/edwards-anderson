#include "solver.hpp"
#include <random>
#include <chrono>
using namespace std;
// Independent score optimization. Row transfer eliminates one column at a time.
I transfer(int L,const vector<I>& J) {
  vector<I> h(L*L),v(L*L);
  int e=0;
  for(int y=0;y<L;y++)for(int x=0;x<L;x++){
    if(x+1<L)h[x+y*L]=J[e++];
    if(y+1<L)v[x+y*L]=J[e++];
  }
  int M=1<<L;
  vector<I> t(M);
  for(int y=0;y<L;y++){
    if(y)for(int x=0;x<L;x++){
      I a=v[x+(y-1)*L];
      for(int s=0;s<M;s++)if(!(s>>x&1)){
        int u=s|(1<<x);
        I p=t[s],q=t[u];
        t[s]=max(p+a,q-a);t[u]=max(p-a,q+a);
      }
    }
    for(int s=0;s<M;s++)for(int x=0;x<L-1;x++)
      t[s]+=((s>>x^s>>(x+1))&1?-1:1)*h[x+y*L];
  }
  return *max_element(t.begin(),t.end());
}
I brute(const FreeSquare& f,const vector<I>& j){
  I best=-INF;
  for(int mask=0;mask<(1<<(f.n-1));mask++){
    I t=0;
    for(int e=0;e<f.m;e++) {
      auto [u,v]=f.bonds[e];
      t+=j[e]*(((mask>>u ^ mask>>v)&1)?-1:1);
    }
    best=max(best,t);
  }
  return best;
}
int main(int argc,char**argv){
  int l=atoi(argv[1]),runs=atoi(argv[2]),k=argc>3?atoi(argv[3]):10;
  mt19937_64 rng(2982681+1234*l); normal_distribution<double> gen;
  vector<int> sp;
  FreeSquare f(l);vector<I> J(f.m);
  auto st=chrono::steady_clock::now();
  for(int i=0;i<runs;i++){
    bool ties=(i%4==1 && l<=16);
    for(auto& z:J)z=ties?int(rng()%7)-3:llround(gen(rng)*(I(1)<<40));
    I score=f.solve(J,sp,k);
    if(l<=14)check(transfer(l,J)==score,"transfer discrepancy");
    if(l<=4 && i<200)check(brute(f,J)==score,"enumeration discrepancy");
  }
  cout<<l<<" "<<runs<<" tests, "<<f.rounds<<" solves, "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<" s\n";
}
