// g++ -O3 -march=native -std=c++17 -o normal normal.cpp
// ./normal side window samples seed gap_cap
#include <cstdio>
#include <cassert>
#include <random>
#include <algorithm>
#include <vector>
#include <iostream>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <string>
using namespace std;
using vec=vector<double>;
struct EdgeSet {
    uint64_t w[12]{};
    void put(int j){w[j>>6]|=1ULL<<(j&63);}
    void pop(int j){w[j>>6]&=~(1ULL<<(j&63));}
    bool get(int j)const{return w[j>>6]>>(j&63)&1;}
    bool contains(const EdgeSet& s,int l)const{
        for(int j=0;j<l;j++)if((w[j]&s.w[j])!=s.w[j])return false;
        return true;
    }
    int inter(const EdgeSet& s,int l)const{
        int x=0; for(int j=0;j<l;j++)x+=__builtin_popcountll(w[j]&s.w[j]);
        return x;
    }
    int size(int l)const{return inter(*this,l);}
    bool operator==(const EdgeSet& b)const{return equal(w,w+12,b.w);}
};
struct Cut {
    EdgeSet D;
    double g=0;
    bool sep=false;
    int k=0;
    double scale=0;
};
struct List {
    vector<Cut> near,avail;
    size_t total=0;
};
struct Frame {
    const int r,n,m,l;
    const double cap;
    vec right,J;
    vector<unsigned char> choices;
    int x=0,y=0,w=0;
    double ground=0;
    int long long nodes=0;
    Frame(int r_,double c):r(r_),n(r*r),m(1<<r),l((n*2+63)/64),cap(c),
       right((n+1)*m),J(2*n),choices(n*m){}
    // Work with the low bit as the last placed spin, oldest at the high bit.
    void suffix(){
        int h=m/2;
        for(int i=n-1;i>=0;i--){
            const double *b=right.data()+(i+1)*m;
            double *a=right.data()+i*m;
            unsigned char* f=choices.data()+i*m;
            const double u=J[2*i+1],L=J[2*i],pin=(i==0?1e9:0.);
            for(int j=0;j<h;j++){
                double left=(j&1)?-L:L;
                double B=b[2*j]+left,C=b[2*j+1]-left-pin;
                a[j]=max(B+u,C-u); f[j]=B+u<C-u;
                a[j+h]=max(B-u,C+u); f[j+h]=B-u<C+u;
            }
        }
        ground=right[0];
    }
    void gauge(){
        int j=0;
        double check=0;
        for(int i=0;i<n;i++){
            int t=choices[i*m+j];
            if((j&1)!=t)J[2*i]*=-1;
            if((j>>(r-1))!=t)J[2*i+1]*=-1;
            check+=J[2*i]+J[2*i+1];
            j=(2*j+t)&(m-1);
        }
        assert(abs(check-ground)<1e-7);
    }
    int deg[330]{},parent[330]{},da[650]{},db[650]{},path[650]{};
    void prep(){
        auto id=[&](int y,int x){return (0<=y&&y<r-1&&0<=x&&x<r-1)?y*(r-1)+x+1:0;};
        for(int i=0;i<n;i++){
            int a=i/r,b=i%r;
            da[2*i]=id(a-1,b-1);db[2*i]=id(a,b-1);
            da[2*i+1]=id(a-1,b-1);db[2*i+1]=id(a-1,b);
        }
        fill(path,path+2*n,0);
        for(int i=min(x/r,y/r)+1;i<=max(x/r,y/r);i++)path[2*(i*r+x%r)+1]=1;
        for(int j=min(x%r,y%r)+1;j<=max(x%r,y%r);j++)path[2*(y/r*r+j)]=1;
        for(int i=0;i<=n;i++){deg[i]=0;parent[i]=i;}
    }
    int findroot(int u){while(parent[u]!=u)u=parent[u];return u;}
    void ps(int i,int j,int parity,int ends,double g,EdgeSet& D,vector<Cut>& out){
        if(i==n)return;
        const int a=j&1,b=j>>(r-1),next=(2*j)&(m-1);
        const double *z=right.data()+(i+1)*m+next;
        double prefix=base[i+1];
        for(int t=0;t<1+(i!=0);t++){
            int e0=2*i,e1=e0+1;
            bool c0=i%r&&t!=a,c1=i>=r&&t!=b;
            double gg=g+(c0?J[e0]:0)+(c1?J[e1]:0);
            if(prefix-2*gg+z[t]<ground-2*cap-1e-8)continue;
            if(!c0&&!c1){ps(i+1,next+t,parity,ends,gg,D,out);continue;}
            int h[2],u[2],v[2],ed[2],k=0,p=parity,ee=ends;
            bool go=true;
            for(int e=e0;e<=e1;e++){
                if(e==e0?!c0:!c1)continue;
                int A=da[e],B=db[e];
                if(deg[A]>=2||deg[B]>=2){go=false;break;}
                int U=findroot(A),V=findroot(B);
                if(U==V){
                    if(ee==2 && !(e==e0&&c1) && gg<=cap+1e-9){
                        D.put(e);
                        out.push_back({D,gg,(p^path[e])!=0});
                        D.pop(e);
                    }
                    go=false;break;
                }
                ee+=(deg[A]?-1:1)+(deg[B]?-1:1);
                parent[U]=V;h[k]=U;u[k]=A;v[k]=B;ed[k]=e;k++;
                deg[A]++;deg[B]++;p^=path[e];D.put(e);
            }
            if(go)ps(i+1,next+t,p,ee,gg,D,out);
            while(k){--k;parent[h[k]]=h[k];deg[u[k]]--;deg[v[k]]--;D.pop(ed[k]);}
        }
    }
    double base[330]{};
    void enumerate(int i,int j,int parity,const double score,EdgeSet& D,vector<Cut>& out){
        if(i==n){
            double g=(ground-score)/2;
            if(g>1e-9)out.push_back({D,g,parity!=0});
            return;
        }
        const int a=j&1,b=j>>(r-1),next=(2*j)&(m-1);
        const double h=a?-J[2*i]:J[2*i],v=b?-J[2*i+1]:J[2*i+1];
        const double* z=right.data()+(i+1)*m+next;
        for(int t=0;t<2;t++){
            if(!i&&t)break;
            double s=score+(t?-h-v:h+v);
            if(s+z[t]<ground-2*cap-1e-8)continue;
            if(i%r&&t!=a)D.put(2*i);
            if(i>=r&&t!=b)D.put(2*i+1);
            enumerate(i+1,next+t,parity^(t&&(i==x||i==y)),s,D,out);
            D.pop(2*i);
            D.pop(2*i+1);
        }
    }
    List available(const vec& X,bool brute=false){
        J=X;suffix();
        double score=0.;for(auto a:J)score+=a;
        assert(abs(score-ground)<1e-7);
        vector<Cut> all;
        EdgeSet D;
        prep();
        for(int i=0;i<n;i++)base[i+1]=base[i]+J[2*i]+J[2*i+1];
        ps(0,0,0,0,0.,D,all);
        List out;
        out.total=all.size();
        sort(all.begin(),all.end(),[](const Cut& a,const Cut& b){return a.g<b.g;});
        for(auto& d:all){

            d.k=d.D.size(l);
            d.scale=2*d.g*sqrt(double(w)/d.k);
            if(d.sep){
                bool good=true;
                for(auto& a:out.near){
                    if(a.g*d.k+1e-8<d.g*d.D.inter(a.D,l)){good=false;break;}
                }
                if(good)out.avail.push_back(d);
            }
            out.near.push_back(d);
        }
        if(brute){
            // Direct test over all spin words for the small cases.
            assert(n<=16);
            vector<Cut> check;
            for(int s=2;s<(1<<n);s+=2){
                if(!(((s>>x)^(s>>y))&1))continue;
                EdgeSet A;double g=0;
                for(int i=0;i<n;i++){
                    if(i%r&&(((s>>i)^(s>>(i-1)))&1)){A.put(2*i);g+=X[2*i];}
                    if(i>=r&&(((s>>i)^(s>>(i-r)))&1)){A.put(2*i+1);g+=X[2*i+1];}
                }
                if(g>cap)continue;
                int k=A.size(l);
                J=X;
                for(int e=0;e<2*n;e++)if(A.get(e))J[e]-=g/k;
                suffix();
                if(abs(ground-(score-g))<1e-8)check.push_back({A,g,true,k});
            }
            assert(check.size()==out.avail.size());
            for(auto& a:check){
                bool found=false;for(auto& d:out.avail)if(d.D==a.D&&abs(d.g-a.g)<1e-7)found=true;
                assert(found);
            }
        }
        return out;
    }
    vec reflect(const vec& X,const Cut& a)const{
        vec Y=X;
        for(int e=0;e<2*n;e++)if(a.D.get(e))Y[e]=2*a.g/a.k-Y[e];
        return Y;
    }
};
#ifndef NO_MAIN
int main(int argc,char** argv){
    if(argc<6)return 1;
    int r=stoi(argv[1]),w=stoi(argv[2]),n=r*r,N=stoi(argv[3]);
    double cap=stod(argv[5]);
    Frame F(r,cap);
    assert(2<=w&&w<=r&&r<=18);
    mt19937_64 rng(stoull(argv[4]));
    normal_distribution<double> z;
    auto probe=[&](){int o=(r-w)/2;int a=uniform_int_distribution<int>(0,w*w-1)(rng);return (a/w+o)*r+(a%w+o);};
    auto start=chrono::steady_clock::now();
    long long total=0,near=0,avail=0,largest=0,edges=0;
    for(int i=0;i<N;i++){
        int x=probe(),y=probe();while(y==x)y=probe();
        F.x=x;F.y=y;F.w=w;
        for(int a=0;a<n;a++){F.J[2*a]=a%r?z(rng):0; F.J[2*a+1]=a>=r?z(rng):0;}
        F.suffix(); F.gauge();vec X=F.J;
        List init=F.available(X,r<=4&&i<30);
        total+=init.total; near+=init.near.size();avail+=init.avail.size();
        largest=max(largest,(long long)init.total);
        // Variable record. A sample header followed by one line per incident move.
        printf("S %d %d %d %zu %zu %zu\n",i,x,y,init.total,init.near.size(),init.avail.size());
        for(auto& a:init.avail){
            vec Y=F.reflect(X,a);
            List B=F.available(Y,r<=4&&i<10);
            bool back=false;
            printf("E %.12g %d %.12g %zu",a.g,a.k,a.scale,B.avail.size());
            for(auto& b:B.avail){
                if(a.D==b.D&&abs(a.g-b.g)<1e-7)back=true;
                printf(" %.12g",b.scale);
            }
            printf("\n");
            assert(back);
            edges+=B.avail.size();
        }
        if(!(i&127))fflush(stdout);
    }
    fprintf(stderr,"r=%d w=%d n=%d meancycles=%.3f meanprim=%.3f meanM=%.3f maxcycles=%lld E adj=%.3f seconds=%.3f\n",r,w,N,double(total)/N,double(near)/N,double(avail)/N,largest,double(edges)/N,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
#endif
