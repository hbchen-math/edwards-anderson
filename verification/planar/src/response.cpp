// Gaussian response using exact frontier optimization at all sites.
// Usage ./response SIDE SAMPLES SEED. One trial represents a common disorder
// and noise, evaluated at all noise levels and both window sizes.
#define NO_MAIN
#include "sector.cpp"
#include <array>
int main(int argc,char**argv){
 if(argc!=4)return 1;
 int r=stoi(argv[1]),N=stoi(argv[2]),n=r*r;
 assert(r>=4&&r<=18&&r%2==0);
 mt19937_64 rng(stoull(argv[3]));normal_distribution<double> gauss;
 Square S(r);
 vec J(2*n),Z(2*n),K(2*n);
 auto sample=[&](vec& X){
  for(int i=0;i<n;i++){
     X[2*i]=i%r?gauss(rng):0;X[2*i+1]=i>=r?gauss(rng):0;
  }
 };
 auto spins=[&](vec& X,bool test){
   word edge,s(n,1),u;
   double c=S.gs(X,0,-1,1,&edge);
   for(int i=1;i<n;i++)
     s[i]=i%r?s[i-1]*edge[2*i]:s[i-r]*edge[2*i+1];
   for(int i=r;i<n;i++)assert(s[i-r]*s[i]==edge[2*i+1]);
   if(test){
      double b=max(S.brute(X,0,n-1,1),S.brute(X,0,n-1,-1));
      assert(abs(c-b)<1e-8);
   }
   return s;
 };
 auto st=chrono::steady_clock::now();
 for(int n0=0;n0<N;n0++){
    sample(J);sample(Z);auto s=spins(J,r==4&&n0<20);
    printf("%d",n0);
    for(int j=-6;j<=1;j++){
       double p=ldexp(1.,j)/r;
       for(int i=0;i<2*n;i++)K[i]=(1-p)*J[i]+sqrt(p*(2-p))*Z[i];
       auto t=spins(K,r==4&&n0<20);
       int a=0,b=0,e=r/4;
       for(int i=0;i<n;i++){
         a+=s[i]*t[i];
         if(e<=i/r&&i/r<e+r/2&&e<=i%r&&i%r<e+r/2)b+=s[i]*t[i];
       }
       printf(" %d %d",a,b);
    }
    printf("\n");if(!(n0%16))fflush(stdout);
 }
 cerr<<r<<" "<<N<<" "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<" s\n";
}
