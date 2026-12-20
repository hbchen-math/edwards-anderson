// Exact integer minimum T-join on the dual of a square with free boundary.
// The certificate checker below is independent of the alternating-tree search.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>
using std::vector;
using std::pair;
using I = int64_t;
constexpr I INF = I(1) << 61;
inline void check(bool ok, const char* why) { if (!ok) throw std::logic_error(why); }
struct Link { int to; I d; };
using Graph = vector<vector<Link>>;
struct Arc { int a=-1,b=-1; };
struct SetNode {
  int base=-1, up=-1, sign=0;
  I z=0, start=0;
  Arc in;
  vector<int> part, leaves;
  vector<Arc> cycle;
};
struct Event {
  I time;
  int a,b;
  I length=0;
  bool operator<(const Event& t) const {return time>t.time;}
};
struct Blossom {
  const Graph& g;
  int n;
  vector<int> top, mate, active, trace;
  vector<I> label;
  vector<SetNode> sets;
  I now=0;
  std::priority_queue<Event> events;
  explicit Blossom(const Graph& graph):g(graph),n(g.size()),top(n),mate(n,-1),label(n),sets(n) {
    std::iota(top.begin(),top.end(),0);
    for(int i=0;i<n;i++){ sets[i].base=i; sets[i].leaves={i}; }
  }
  I price(int i) const {
    const auto& s=sets[top[i]];
    return label[i]+s.sign*(now-s.start);
  }
  void freeze(int b) {
    auto& s=sets[b];
    if(!s.sign) return;
    I delta=s.sign*(now-s.start);
    if(b>=n) s.z+=delta;
    check(s.z>=0,"negative dual");
    for(int v:s.leaves) label[v]+=delta;
    s.sign=0;
  }
  void clearTree() {
    for(int b:active) freeze(b);
    active.clear();
    events={}; now=0;
  }
  void touch(int b, Arc in, int sign, const vector<int>* promote=nullptr) {
    auto& s=sets[b];
    check(s.sign==0 && s.up<0,"bad visit");
    s.sign=sign; s.start=now; s.in=in; active.push_back(b);
    if(sign<0) {
      if(b>=n) events.push({now+s.z,-1,b});
      return;
    }
    for(int i:(promote?*promote:s.leaves)) for(auto a:g[i]) {
      int j=a.to,c=top[j];
      if(c==b || sets[c].sign<0)continue;
      I slack=2*a.d-price(i)-price(j);
      check(slack>=0,"external slack");
      if(sets[c].sign>0) {
        check(!(slack&1),"nonintegral event");
        slack/=2;
      }
      events.push({now+slack,i,j,a.d});
    }
  }
  vector<int> chain(int b) const {
    vector<int> l;
    for(;;) {
      l.push_back(b);
      int a=sets[b].in.a;
      if(a<0) break;
      b=top[a];
    }
    return l;
  }
  void contract(int i,int j) {
    auto x=chain(top[i]),y=chain(top[j]);
    int root=-1;
    while(!x.empty() && !y.empty() && x.back()==y.back()){
      root=x.back(); x.pop_back();y.pop_back();
    }
    check(root>=0 && sets[root].sign==1,"bad common ancestor");
    SetNode s; s.base=sets[root].base;
    s.part.push_back(root);
    for(auto k=x.rbegin();k!=x.rend();k++) {
      s.part.push_back(*k);s.cycle.push_back(sets[*k].in);
    }
    s.cycle.push_back({i,j});
    for(int k:y) {
      s.part.push_back(k);
      auto a=sets[k].in;s.cycle.push_back({a.b,a.a});
    }
    int id=sets.size(); Arc in=sets[root].in;
    check(s.part.size()>=3 && s.part.size()%2==1,"bad circuit");
    vector<int> promote;
    for(int k:s.part){
      if(sets[k].sign<0) promote.insert(promote.end(),sets[k].leaves.begin(),sets[k].leaves.end());
      freeze(k);
      auto& p=sets[k];p.up=id;
      s.leaves.insert(s.leaves.end(),p.leaves.begin(),p.leaves.end());
      for(int v:p.leaves) top[v]=id;
    }
    sets.push_back(std::move(s));touch(id,in,1,&promote);
  }
  void expose(int b,int v) {
    auto& s=sets[b];
    if(s.base==v)return;
    check(b>=n,"leaf rebase");
    int child=v;
    while(sets[child].up!=b) {
      child=sets[child].up;
      check(child>=0,"child missing");
    }
    int m=s.part.size();
    int t=std::find(s.part.begin(),s.part.end(),child)-s.part.begin();
    expose(child,v);
    for(int k=1;k<m;k+=2){
      int q=(t+k)%m;
      auto [i,j]=s.cycle[q];
      expose(s.part[q],i);expose(s.part[(q+1)%m],j);
      mate[i]=j;mate[j]=i;
    }
    s.base=v;
  }
  void augment(int i,int j) {
    for(;;) {
      int b=top[i],c=top[j];
      int y=sets[b].in.a;
      expose(b,i);expose(c,j);
      mate[i]=j;mate[j]=i;
      if(y<0)return;
      auto a=sets[top[y]].in;
      i=a.a;j=a.b;
    }
  }
  void expand(int id) {
    freeze(id);
    auto& s=sets[id];
    check(s.z==0,"bad expansion");
    for(int k:s.part) {
      sets[k].up=-1;
      for(int v:sets[k].leaves)top[v]=k;
    }
    s.up=-2;
    int m=s.part.size();
    int p=std::find(s.part.begin(),s.part.end(),top[s.in.b])-s.part.begin();
    int b=std::find(s.part.begin(),s.part.end(),top[s.base])-s.part.begin();
    int dir=((b-p+m)%m)%2 ? -1:1;
    Arc prev=s.in;
    for(int t=0;;t++) {
      touch(s.part[p],prev,(t%2)?1:-1);
      if(p==b) break;
      int q=(p+dir+m)%m;
      if(dir==1)prev=s.cycle[p];
      else{auto a=s.cycle[q];prev={a.b,a.a};}
      p=q;
    }
    for(int k:s.part)if(!sets[k].sign)for(int v:sets[k].leaves)for(auto a:g[v]){
      if(sets[top[a.to]].sign!=1)continue;
      I slack=2*a.d-price(v)-price(a.to);
      check(slack>=0,"bad reactivation");
      events.push({now+slack,a.to,v,a.d});
    }
  }
  bool grow(int root){
    for(;;){
      touch(top[root],{-1,-1},1);
      bool restart=false;
      while(!events.empty()) {
        auto [t,i,j,dist]=events.top();events.pop();
        if(i<0) {
          if(sets[j].up>=0 || sets[j].sign!=-1)continue;
          now=t; expand(j); continue;
        }
        int b=top[i], c=top[j];
        if(b==c || sets[c].sign<0 || sets[b].sign!=1) continue;
        now=t;
        if(price(i)+price(j)!=2*dist)continue;
        if(sets[c].sign>0) {
          contract(i,j);continue;
        }
        int v=sets[c].base,u=mate[v];
        if(u<0) {
          clearTree();augment(i,j);return true;
        }
        touch(c,{i,j},-1);touch(top[u],{v,u},1);
      }
      if(!restart){clearTree();return false;}
    }
  }
  bool solve() {
    // Initialize a feasible dual from nearest-neighbor distances.
    for(int i=0;i<n;i++){
      label[i]=INF;
      for(auto a:g[i])label[i]=std::min(label[i],a.d);
      if(label[i]==INF)return false;
    }
    for(int i=0;i<n;i++)if(mate[i]<0){
      I best=INF;
      int v=-1;
      for(auto a:g[i]){
        I price=2*a.d-label[a.to];
        if(price<best || (price==best && mate[a.to]<0)){
          best=price;v=a.to;
        }
      }
      label[i]=best;
      if(mate[v]<0){mate[i]=v;mate[v]=i;}
    }

    for(int v=0;v<n;v++)if(mate[v]<0 && !grow(v))return false;
    return true;
  }
  // Prices include the dual variables of the odd sets containing each leaf.
  I verify() const {
    I dual=std::accumulate(label.begin(),label.end(),I(0)), primal=0;
    for(int b=n;b<(int)sets.size();b++) {
      auto& s=sets[b];
      check(s.z>=0 && s.leaves.size()%2==1,"invalid odd dual");
      if(!s.z) continue;
      dual-=I(s.leaves.size()-1)*s.z;
      for(int i:s.leaves) {
        int v=i; while(v>=0 && v!=b)v=sets[v].up;
        check(v==b,"membership");
      }
    }
    for(int i=0;i<n;i++){
      int j=mate[i];
      check(j>=0 && i!=j && mate[j]==i,"bad primal");
      bool found=false;
      for(auto e:g[i])if(e.to>i) {
        I slack=2*e.d-label[i]-label[e.to];
        if(slack<0) {
          int a=sets[i].up,b=sets[e.to].up;
          while(a>=0 && b>=0) {
            if(a==b){slack+=2*sets[a].z; a=sets[a].up;b=sets[b].up;}
            else if(a<b) a=sets[a].up;
            else b=sets[b].up;
          }
        }
        check(slack>=0,"dual infeasible");
        if(e.to==j){found=true;primal+=e.d;}
      }
      check(j<i || found,"edge missing");
    }
    check(2*primal==dual,"primal-dual discrepancy");
    return primal;
  }
};

struct FreeSquare {
  struct A {int to,edge;};
  int L,n,m,nf,outer;
  vector<vector<A>> D;
  vector<pair<int,int>> bonds;
  vector<int> mark,defect,prev,from,touched;
  vector<I> dist,w;
  vector<char> unsat;
  Graph g;
  vector<I> radius;
  int rounds=0;
  FreeSquare(int r):L(r),n(r*r),m(2*r*(r-1)),nf((r-1)*(r-1)+1),outer(nf-1),
     D(nf),mark(nf),prev(nf),from(nf),dist(nf,INF),w(m),unsat(m) {
    auto face=[this](int x,int y){return x>=0&&x<L-1&&y>=0&&y<L-1?x+(L-1)*y:outer;};
    auto add=[&](int u,int v,int f,int h){
      int e=bonds.size(); bonds.emplace_back(u,v);
      D[f].push_back({h,e});D[h].push_back({f,e});
    };
    for(int y=0;y<L;y++)for(int x=0;x<L;x++){
      int v=x+L*y;
      if(x+1<L) add(v,v+1,face(x,y),face(x,y-1));
      if(y+1<L) add(v,v+L,face(x,y),face(x-1,y));
    }
  }
  struct Visit {
    I d;int i;
    bool operator<(const Visit& u)const{return d>u.d;}
  };
  template<class F> void search(int i,I limit,F visit) {
    std::priority_queue<Visit> q;
    int v=defect[i];dist[v]=0;touched.push_back(v);q.push({0,v});
    while(!q.empty()){
      auto [d,a]=q.top();q.pop();
      if(d>limit) break;
      if(d!=dist[a])continue;
      if(mark[a]>=0 && mark[a]!=i && !visit(mark[a],d))break;
      for(auto [b,e]:D[a]){
        I value=d+w[e];
        if(value<dist[b] && value<=limit) {
          if(dist[b]==INF)touched.push_back(b);
          dist[b]=value;q.push({value,b});prev[b]=a;from[b]=e;
        }
      }
    }
    for(int a:touched)dist[a]=INF;
    touched.clear();
  }
  bool addEdge(int i,int j,I d) {
    for(auto a:g[i])if(a.to==j)return false;
    g[i].push_back({j,d});g[j].push_back({i,d});return true;
  }
  void neighbors(int k) {
    for(int i=0;i<(int)defect.size();i++){
      int count=0;radius[i]=INF;
      search(i,INF,[&](int j,I d){
        addEdge(i,j,d);
        if(++count>=k){radius[i]=d;return false;}
        return true;
      });
    }
  }
  // If d(i,j) < (l_i+l_j)/2, one endpoint has price > d(i,j).
  // Complete all violated constraints before accepting a sparse certificate.
  bool complete(const Blossom& b) {
    const auto& l=b.label;
    // LCA in the laminar family. The first visit of each singleton
    // locates the common part of two odd-set prices.
    vector<I> height;
    vector<int> place(l.size(),-1);
    auto visit=[&](auto&& self,int a,I z)->void {
      z+=b.sets[a].z;
      if(a<(int)l.size())place[a]=height.size();
      height.push_back(z);
      for(int x:b.sets[a].part) {
        self(self,x,z);
        height.push_back(z);
      }
    };
    for(int a=0;a<(int)b.sets.size();a++)if(b.sets[a].up==-1) {
      height.push_back(0);visit(visit,a,0);
    }
    vector<vector<I>> rmq(1,std::move(height));
    for(int h=1;2*h<=(int)rmq[0].size();h*=2){
      vector<I> u(rmq[0].size()-2*h+1);
      for(int a=0;a<(int)u.size();a++)u[a]=std::min(rmq.back()[a],rmq.back()[a+h]);
      rmq.push_back(std::move(u));
    }
    auto common=[&](int i,int j){
      int a=place[i],c=place[j];if(a>c)std::swap(a,c);
      int p=31-__builtin_clz(c-a+1);
      return std::min(rmq[p][a],rmq[p][c-(1<<p)+1]);
    };
    bool ok=true;
    for(int i=0;i<(int)defect.size();i++)if(l[i]>radius[i]){
      search(i,l[i],[&](int j,I d){
        if(2*d<l[i]+l[j] && 2*(d+common(i,j))<l[i]+l[j] && addEdge(i,j,d)) ok=false;
        return true;
      });
    }
    return ok;
  }
  I solve(const vector<I>& J,vector<int>& spin,int k=10) {
    check((int)J.size()==m,"coupling size");
    defect.clear(); std::fill(unsat.begin(),unsat.end(),0);
    for(int e=0;e<m;e++)w[e]=std::abs(J[e]);
    for(int f=0;f<nf;f++){
      int parity=0;
      for(auto [b,e]:D[f]) parity^=(J[e]<0);
      mark[f]=-1;
      if(parity){mark[f]=defect.size();defect.push_back(f);}
    }
    int N=defect.size();check(N%2==0,"defect parity");
    g.clear();g.resize(N);radius.resize(N);
    neighbors(k);
    I cost=0;
    for(int rep=0;;rep++) {
      rounds++;
      Blossom b(g);
      if(!b.solve()){
        check(k<N,"no matching");k=std::min(N,2*k);neighbors(k);continue;
      }
      if(!complete(b)){
        if(rep>1){k=std::min(N,k*2); neighbors(k);}
        continue;
      }
      cost=b.verify();
      for(int i=0;i<N;i++){
        int j=b.mate[i];if(i>=j)continue;
        bool found=false;
        search(i,INF,[&](int t,I d){
          if(t!=j)return true;
          for(int u=defect[t];u!=defect[i];u=prev[u])unsat[from[u]]^=1;
          found=true;return false;
        });
        check(found,"unreachable");
      }
      break;
    }
    spin.assign(n,0);spin[0]=1;
    I score=0;
    for(int e=0;e<m;e++){
      auto [u,v]=bonds[e];int rel=(J[e]<0)^unsat[e]?-1:1;
      check(spin[u]!=0,"traversal");
      if(spin[v]==0)spin[v]=spin[u]*rel;
      check(spin[u]*spin[v]==rel,"plaquette");
      score+=J[e]*rel;
    }
    check(score==std::accumulate(w.begin(),w.end(),I(0))-2*cost,"T-join objective");
    return score;
  }
};
