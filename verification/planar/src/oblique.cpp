// g++ -O3 -march=native -std=c++17 -o oblique oblique.cpp
#define NO_MAIN
#include "cycles.cpp"
#include <array>
struct Option {
   Cut a;
   EdgeSet B;
   double scale,q,total;
};
vector<Option> moves(Frame& F,const vec& X,bool checked){
   List L=F.available(X,checked);
   vector<Option> M;
   for(auto& a:L.near)if(a.sep){
       vector<int> edges;
       int at[330][2],deg[330]{};
       for(int j=0;j<2*F.n;j++)if(a.D.get(j)){
          int u=F.da[j],v=F.db[j];
          at[u][deg[u]++]=j;at[v][deg[v]++]=j;edges.push_back(j);
       }
       vector<int> cycle;
       int e=edges[0],v=min(F.da[e],F.db[e]);
       do{
          cycle.push_back(e);
          v=F.da[e]^F.db[e]^v;
          assert(deg[v]==2);
          e=at[v][0]^at[v][1]^e;
          assert((int)cycle.size()<=a.k);
       }while(e!=edges[0]);
       assert((int)cycle.size()==a.k);
       auto trial=[&](EdgeSet B,double prior){
           int l=B.size(F.l);if(!l)return;
           for(auto& b:L.near){
               if(b.g>=a.g)break;
               if(b.g*l+1e-9<a.g*B.inter(b.D,F.l))return;
           }
           double sum=0;
           for(int j:cycle)if(B.get(j))sum+=X[j];
           double t=a.g/l, logq=2*t*(sum-a.g);
           double q=prior*exp(min(0.,logq));
           M.push_back({a,B,2*a.g*sqrt(double(F.w)/l),q,t});
       };
       trial(a.D,1.);
       for(int i=0;i<a.k;i++){
          EdgeSet C;
          C.put(cycle[i]);
          trial(C,1./a.k);
          for(int j=2;j<a.k;j++){
             C.put(cycle[(i+j-1)%a.k]);
             if(j==(a.k+3)/4 || j==(a.k+1)/2 || j==(3*a.k+3)/4 || j==a.k-1)trial(C,1./a.k);
          }
       }
       for(int b=0;b<2;b++){
          EdgeSet D,E;
          for(int j=0;j<a.k;j++){
            if((j&1)==b)D.put(cycle[j]);
            if((cycle[j]&1)==b)E.put(cycle[j]);
          }
          trial(D,.5);trial(E,.5);
       }
   }
   return M;
}
vec invert(const Frame& F,const vec& X,const Option& a){
    vec Y=X;
    for(int e=0;e<2*F.n;e++)if(a.a.D.get(e))Y[e]=-Y[e]+(a.B.get(e)?2*a.total:0.);
    return Y;
}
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
  constexpr double limits[]={.25,.5,.75,1.,1.25,1.5,2.,3.,4.,100.};
  int count=0;
  for(int it=0;it<N;it++){
    int x=probe(),y=probe();while(y==x)y=probe();
    F.x=x;F.y=y;F.w=w;
    for(int i=0;i<n;i++){F.J[2*i]=i%r?z(rng):0.;F.J[2*i+1]=i>=r?z(rng):0.;}
    F.suffix();F.gauge();vec X=F.J;
    auto M=moves(F,X,r<=4&&it<10);
    sort(M.begin(),M.end(),[](const Option&a,const Option&b){return a.scale<b.scale;});
    vector<Option> neighbors;
    size_t j=0;double A=0,win=1e290;
    printf("%d %d %d %zu",it,x,y,M.size());
    for(double c:limits){
       bool updated=false;size_t winner=0;
       for(;j<M.size()&&M[j].scale<=c;j++){
          A+=M[j].q;
          double u=exponential_distribution<double>(M[j].q)(pick);
          if(u<win){win=u;updated=true;winner=j;}
       }
       if(updated){
          count++;
          vec Y=invert(F,X,M[winner]);
          neighbors=moves(F,Y,false);
          bool back=false;
          for(auto& b:neighbors)if(b.a.D==M[winner].a.D && b.B==M[winner].B && abs(b.scale-M[winner].scale)<1e-7){
             vec Z=invert(F,Y,b);
             for(int k=0;k<2*n;k++)assert(abs(Z[k]-X[k])<1e-7);
             back=true;break;
          }
          assert(back);
       }
       double B=0;
       for(auto& a:neighbors)if(a.scale<=c)B+=a.q;
       assert((B>0)==(A>0));
       printf(" %.10g %.10g",A,B);
    }
    printf("\n");if(!(it&63))fflush(stdout);
  }
  fprintf(stderr,"r=%d w=%d n=%d cap=%.2f neighbors=%d seconds=%.3f\n",r,w,N,cap,count,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
