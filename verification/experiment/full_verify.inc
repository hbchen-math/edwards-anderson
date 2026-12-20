// Additional checker. Independently recompute all distances and cut prices.
// This is deliberately quadratic in the number of defects and used on a subset.
void full_verify(const Blossom& b, I cost) {
  using W = __int128_t;
  const int N=defect.size();
  vector<vector<I>> shared(N,vector<I>(N));
  vector<I> leaf=b.label;
  vector<int> bin(N,-1);
  W dual=0,primal=0;
  for(int a=N;a<(int)b.sets.size();a++){
    auto& S=b.sets[a];
    if(!S.z)continue;
    check(S.z>0 && S.leaves.size()%2,"full verifier odd price");
    for(int u:S.leaves){
      check(0<=u && u<N && bin[u]!=a,"full verifier odd set");
      bin[u]=a;leaf[u]-=S.z;
      for(int v:S.leaves)shared[u][v]+=S.z;
    }
    dual+=S.z;
  }
  for(int i=0;i<N;i++){
    int t=b.mate[i];
    check(t>=0 && t<N && t!=i && b.mate[t]==i,"full verifier pairing");
    dual+=leaf[i];
    vector<I> d(nf,INF);
    using Entry=pair<I,int>;
    std::priority_queue<Entry,vector<Entry>,std::greater<Entry>> q;
    q.push({0,defect[i]});d[defect[i]]=0;
    while(!q.empty()){
      auto [s,u]=q.top();q.pop();
      if(s!=d[u])continue;
      for(auto [v,e]:D[u]){
        if(d[v]>s+w[e]){d[v]=s+w[e];q.push({d[v],v});}
      }
    }
    for(int j=i+1;j<N;j++){
      W cut=W(shared[i][i])+shared[j][j]-2*W(shared[i][j]);
      check(W(leaf[i])+leaf[j]+cut<=2*W(d[defect[j]]),"full verifier cut");
    }
    if(i<t)primal+=d[defect[t]];
  }
  check(primal==cost && dual==2*primal,"full verifier objectives");
}
