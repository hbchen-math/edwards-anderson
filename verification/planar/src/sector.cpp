// g++ -O3 -march=native -std=c++17 -o sector sector.cpp
// Run: ./sector SIDE SAMPLES SEED [WINDOW_SIDE]
#include <iostream>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <cassert>
#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <chrono>
using namespace std;
using vec=vector<double>;
using word=vector<int>;
struct Square {
  int r,n,m;
  vector<unsigned char> from;
  vec a,b;
  Square(int R):r(R),n(r*r),m(1<<r),from((size_t)n*m),a(m),b(m){}
  double gs(const vec& J,int x,int y,int sign,word* winner=nullptr){
    int h=m>>1;
    fill(a.begin(),a.end(),0.);
    // oldest frontier bit is MSB. New bit is LSB.
    for(int i=0;i<n;i++){
      unsigned char* f=from.data()+(size_t)m*i;
      double u=J[2*i+1],l=J[2*i];
      int pin=(i==x?1:(i==y?sign:0));
      double p=pin<0?-1e9:0.,q=pin>0?-1e9:0.;
      if(winner){
        for(int j=0;j<h;j++){
          double t=(j&1)?-l:l, s0=a[j],s1=a[j+h];
          double A=s0+u,B=s1-u,C=s0-u,D=s1+u;
          b[2*j]=max(A,B)+t+p; b[2*j+1]=max(C,D)-t+q;
          f[2*j]=A<B; f[2*j+1]=C<D;
        }
      }else{
        for(int j=0;j<h;j++){
          double t=(j&1)?-l:l, s0=a[j],s1=a[j+h];
          b[2*j]=max(s0+u,s1-u)+t+p;
          b[2*j+1]=max(s0-u,s1+u)-t+q;
        }
      }
      a.swap(b);
    }
    int j=max_element(a.begin(),a.end())-a.begin();
    double ans=a[j];
    if(winner){
      word s(n);
      for(int i=n-1;i>=0;i--){
        s[i]=1-2*(j&1);
        j=(j>>1)+h*from[(size_t)i*m+j];
      }
      winner->resize(2*n);
      double v=0.;
      for(int i=0;i<n;i++){
        (*winner)[2*i]=i%r?s[i]*s[i-1]:0;
        (*winner)[2*i+1]=i>=r?s[i]*s[i-r]:0;
        v+=J[2*i]*(*winner)[2*i]+J[2*i+1]*(*winner)[2*i+1];
      }
      assert(abs(v-ans)<1e-7&&s[x]==1&&(y<0||s[y]==sign));
    }
    return ans;
  }
  double brute(const vec& J,int x,int y,int sign){
    assert(n<=16);
    double best=-1e12;
    for(int j=0;j<(1<<n);j++){
      if((j>>x&1)||(j>>y&1)!=(sign<0))continue;
      double s=0.;
      for(int i=0;i<n;i++){
        if(i%r)s+=J[2*i]*(1-2*(((j>>i)^(j>>(i-1)))&1));
        if(i>=r)s+=J[2*i+1]*(1-2*(((j>>i)^(j>>(i-r)))&1));
      }
      best=max(s,best);
    }
    return best;
  }
};
#ifndef NO_MAIN
int main(int argc,char** argv){
  if(argc<4)return 1;
  int r=stoi(argv[1]),n=r*r,N=stoi(argv[2]),w=argc>4?stoi(argv[4]):r;
  assert(2<=w&&w<=r&&r<=18);
  mt19937_64 rng(stoull(argv[3]));
  normal_distribution<double> z;
  Square S(r);
  vec J(2*n),K(2*n);
  word u,v;
  auto probe=[&](){int o=(r-w)/2;int a=uniform_int_distribution<int>(0,w*w-1)(rng);return (a/w+o)*r+(a%w+o);};
  auto start=chrono::steady_clock::now();
  for(int iter=0;iter<N;iter++){
    int x=probe(),y=probe();while(y==x)y=probe();
    for(int i=0;i<n;i++){J[2*i]=i%r?z(rng):0.;J[2*i+1]=i>=r?z(rng):0.;}
    double A=S.gs(J,x,y,1,&u),B=S.gs(J,x,y,-1,&v);
    if(iter<20&&r<=4){
      assert(abs(A-S.brute(J,x,y,1))<1e-8);
      assert(abs(B-S.brute(J,x,y,-1))<1e-8);
    }
    int s=1;
    if(A<B){swap(A,B);u.swap(v);s=-1;}
    int k=0,ki=0;
    for(int e=0;e<2*n;e++)if(u[e]!=v[e]){
      k++;
      int o=(r-w)/2,i=e/2,j=i-(e%2?r:1);
      if(j%r>=o&&j/r>=o&&i%r<o+w&&i/r<o+w)ki++;
    }
    double g=(A-B)/2;assert(k>0&&ki>0&&g>0);
    auto excursion=[&](double t){
      for(int e=0;e<2*n;e++)K[e]=J[e]-t*g*(u[e]-v[e])/(2*k);
      double d=S.gs(K,x,y,s)-(A-t*g);
      if(iter<20&&r<=4)assert(abs(S.gs(K,x,y,s)-S.brute(K,x,y,s))<1e-8);
      assert(d>=-1e-8);
      return max(d,0.);
    };
    double loss=excursion(2.);
    bool reverse=loss<=1e-8;
    bool facet=reverse||excursion(1.)<=1e-8;
    int dist=abs(x/r-y/r)+abs(x%r-y%r);
    printf("%d %d %d %d %d %d %d %.12g %d %d %.12g\n",r,w,x,y,dist,k,ki,g,int(reverse),int(facet),loss/(2*g));
    if((iter&127)==0)fflush(stdout);
  }
  fprintf(stderr,"r=%d w=%d samples=%d seconds=%.3f\n",r,w,N,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
#endif
