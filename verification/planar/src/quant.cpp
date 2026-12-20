// g++ -O3 -march=native -std=c++17 -o quant quant.cpp
#define NO_MAIN
#include "cycles.cpp"
#include <array>
struct Option {
   Cut a;
   EdgeSet B;
   double q,lo,back,d; int l;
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
           // X=Y+(g/l)1_B. With Y and G_D Y as transverse basepoints
           // the two positive rays meet the closed cone in [a+,infty),[a-,infty).
           double lo=0.,back=0.;
           vector<pair<const Cut*,int>> cand;
           bool bad=false;
           for(auto& b:L.near){
               if(b.g>=a.g-1e-11)break;
               int k=B.inter(b.D,F.l);
               if(!k || b.g*l>=(a.g+F.cap)*k)continue;
               if(k==l)return;
               lo=max(lo,(a.g*k-b.g*l)/k);
               back=max(back,(a.g*k-b.g*l)/(l-k));
               if(back>=F.cap)return;
               cand.push_back({&b,k});
           }
           if(cand.size()>1 && lo>0){
              // Every cut is a disjoint union of primitive cuts. A violated
              // constraint has one with all summands relevant and cost <g.
              auto scan=[&](auto&& self,size_t j,double gap,int hits,EdgeSet mask)->void{
                 for(size_t i=j;i<cand.size()&&!bad;i++){
                    const Cut& b=*cand[i].first;
                    if(gap+b.g>=a.g-1e-11)break;
                    if(mask.inter(b.D,F.l))continue;
                    double gg=gap+b.g;
                    int kk=hits+cand[i].second;
                    if(kk==l){bad=true;return;}
                    back=max(back,(a.g*kk-gg*l)/(l-kk));
                    if(back>F.cap){bad=true;return;}
                    EdgeSet tmp=mask;
                    for(int t=0;t<F.l;t++)tmp.w[t]|=b.D.w[t];
                    self(self,i+1,gg,kk,tmp);
                 }
              };
              scan(scan,0,0.,0,EdgeSet{});
           }
           if(bad)return;


           if(checked&&F.r<=3){
               double al=0,be=0;
               for(int s=2;s<(1<<F.n);s+=2){
                   double cost=0;int hits=0;
                   for(int i=0;i<F.n;i++)for(int h=0;h<2;h++){
                       if(!(h?(i>=F.r):(i%F.r)))continue;
                       if(((s>>i)^(s>>(i-(h?F.r:1))))&1){
                           cost+=X[2*i+h];hits+=B.get(2*i+h);
                       }
                   }
                   if(cost>a.g-1e-9||!hits)continue;
                   assert(hits<l);
                   al=max(al,a.g-l*cost/hits);
                   be=max(be,(a.g*hits-l*cost)/(l-hits));
               }
               assert(abs(al-lo)<1e-7&&abs(be-back)<1e-7);
           }
           double sum=0;
           for(int j:cycle)if(B.get(j))sum+=X[j];
           // Unnormalized heights after completing the square (the same
           // discarded factor on both rays). Compare erfc in matching tails.
           M.push_back({a,B,prior,lo,back,sum-a.g,l});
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
long double interval(double L,double H,double d,int b){
    if(H<=L)return 0;
    const long double z=1.L/sqrtl(2.L*b);
    long double l=(L+d)*z,h=(H+d)*z;
    return (l>0)?erfcl(l)-erfcl(h):erfcl(-h)-erfcl(-l);
}
long double mass(const Option& a,const Frame& F,double c){
    double A=c*sqrt(double(a.l)/F.w);
    if(a.a.g+a.back>=A)return -1;
    long double v=interval(a.lo,a.a.g,a.d,a.l);
    long double m=min(interval(a.lo,min(A-a.back,F.cap),a.d,a.l),
                      interval(a.back,min(A-a.lo,F.cap),-a.d,a.l));
    return m-v;
}
vec invert(const Frame& F,const vec& X,const Option& a,double c){
    long double v=mass(a,F,c);
    assert(v>0);
    double lo=a.back,hi=F.cap;
    for(int j=0;j<60;j++){
        double h=(lo+hi)/2;
        if(interval(a.back,h,-a.d,a.l)<v)lo=h;else hi=h;
    }
    assert((a.a.g+hi)*sqrt(double(F.w)/a.l)<=c+1e-7);
    vec Y=X;
    for(int e=0;e<2*F.n;e++)if(a.a.D.get(e))
        Y[e]=-Y[e]+(a.B.get(e)?(a.a.g+hi)/a.l:0.);
    return Y;
}
#ifndef NO_QUANT_MAIN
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
  constexpr double limits[]={.25,.5,1.,100.};
  int count=0;
  for(int it=0;it<N;it++){
    int x=probe(),y=probe();while(y==x)y=probe();
    F.x=x;F.y=y;F.w=w;
    for(int i=0;i<n;i++){F.J[2*i]=i%r?z(rng):0.;F.J[2*i+1]=i>=r?z(rng):0.;}
    F.suffix();F.gauge();vec X=F.J;
    auto M=moves(F,X,r<=4&&it<10);
    printf("%d %d %d %zu",it,x,y,M.size());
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
#endif
