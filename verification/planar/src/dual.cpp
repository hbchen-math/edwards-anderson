#define NO_QUANT_MAIN
#include "quant.cpp"
int main(int argc,char** argv){
  if(argc<6)return 1;
  int r=stoi(argv[1]),w=stoi(argv[2]),n=r*r,N=stoi(argv[3]);
  double cap=stod(argv[5]);
  Frame F(r,cap);
  assert(2<=w&&w<=r&&r<=18);
  mt19937_64 rng(stoull(argv[4])),pick(stoull(argv[4])+70754321);
  normal_distribution<double> z;
  auto probe=[&](){int o=(r-w)/2;int a=uniform_int_distribution<int>(0,w*w-1)(rng);return (a/w+o)*r+(a%w+o);};
  auto start=chrono::steady_clock::now();
  assert(w==r);
  constexpr double limits[]={.75};
  Frame G(r, .375*sqrt(double((r-1)*(r-1)+1)/w)+1e-8);
  int count=0;
  for(int it=0;it<N;it++){
    int x=probe(),y=probe();while(y==x)y=probe();
    F.x=x;F.y=y;F.w=w;
    for(int i=0;i<n;i++){F.J[2*i]=i%r?z(rng):0.;F.J[2*i+1]=i>=r?z(rng):0.;}
    F.suffix();F.gauge();vec X=F.J;
    G.x=x; G.y=y; G.w=w;
    auto all=G.available(X,r<=4&&it<10);
    int degree=0;
    for(const auto& a:all.avail) if(a.scale<=.75+1e-9) ++degree;
    auto M=moves(F,X,r<=4&&it<10);
    printf("%d %d %d %d",it,x,y,degree);
    for(double c:limits){
       double A=0,win=1e290;vector<Option> neighbors;
       bool updated=false;size_t winner=0;
       for(size_t j=0;j<M.size();j++){
          if(mass(M[j],F,c)<=0)continue;
          A+=M[j].q;
          double u=exponential_distribution<double>(M[j].q)(pick);
          if(u<win){win=u;updated=true;winner=j;}
       }
       if(updated){
          count++;
          vec Y=invert(F,X,M[winner],c);
          neighbors=moves(F,Y,false);
          bool back=false;
          for(auto& b:neighbors)if(b.a.D==M[winner].a.D && b.B==M[winner].B && mass(b,F,c)>0){
             vec Z=invert(F,Y,b,c);
             for(int k=0;k<2*n;k++)assert(abs(Z[k]-X[k])<1e-7);
             back=true;break;
          }
          assert(back);
       }
       double B=0;
       for(auto& a:neighbors)if(mass(a,F,c)>0)B+=a.q;
       assert((B>0)==(A>0));
       printf(" %.10g %.10g",A,B);
    }
    printf("\n");if(!(it&63))fflush(stdout);
  }
  fprintf(stderr,"r=%d w=%d n=%d cap=%.2f neighbors=%d seconds=%.3f\n",r,w,N,cap,count,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
