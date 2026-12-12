// Balanced distance refinement using directed clade averages and Pauplin length.
struct BalancedRefiner {
 Tree&t;const vector<float>&D;int n,N;vector<vector<float>>profile;vector<int>size;
 BalancedRefiner(Tree&tree,const vector<float>&dist):t(tree),D(dist),n(t.n),N(t.v.size()),profile(3*N),size(3*N){for(int a=n;a<N;a++)for(int z=0;z<3;z++)profile[3*a+z].resize(n);}
 int slot(int a,int b)const{for(int z=0;z<(int)t.v[a].adj.size();z++)if(t.v[a].adj[z]==b)return z;throw runtime_error("Missing BME edge");}
 const float*get(int a,int b)const{return a<n?&D[(size_t)a*n]:profile[3*a+slot(a,b)].data();}
 int count(int a,int b)const{return a<n?1:size[3*a+slot(a,b)];}
 void merge(int a,int b){if(a<n)return;int c[2],k=0;for(int x:t.v[a].adj)if(x!=b)c[k++]=x;const float*x=get(c[0],a),*y=get(c[1],a);float*z=profile[3*a+slot(a,b)].data();
  #pragma omp simd
  for(int i=0;i<n;i++)z[i]=.5f*(x[i]+y[i]);size[3*a+slot(a,b)]=count(c[0],a)+count(c[1],a);
 }
 void rebuild(){vector<int>par(N,-1),order{n};par[n]=n;for(size_t i=0;i<order.size();i++)for(int b:t.v[order[i]].adj)if(b!=par[order[i]]){par[b]=order[i];order.push_back(b);}for(int i=(int)order.size()-1;i>0;i--)merge(order[i],par[order[i]]);for(int a:order)for(int b:t.v[a].adj)if(par[b]==a)merge(a,b);}
 double average(const float*x,int a,int p)const{if(a<n)return x[a];double total=0;for(int b:t.v[a].adj)if(b!=p)total+=.5*average(x,b,a);return total;}
 double between(int a,int pa,int b,int pb)const{if(count(a,pa)>count(b,pb))return average(get(a,pa),b,pb);return average(get(b,pb),a,pa);}
 double objective()const{double sum=0;for(int a=0;a<n;a++)sum+=get(t.v[a].adj[0],a)[a];return .5*sum;}
 struct Move {int u,v,x,y;double gain,branch;};
 void apply(const Move&m){int ux=slot(m.u,m.x),vy=slot(m.v,m.y),xu=slot(m.x,m.u),yv=slot(m.y,m.v);double lx=t.v[m.u].len[ux],ly=t.v[m.v].len[vy];t.v[m.u].adj[ux]=m.y;t.v[m.u].len[ux]=ly;t.v[m.v].adj[vy]=m.x;t.v[m.v].len[vy]=lx;t.v[m.x].adj[xu]=m.v;t.v[m.y].adj[yv]=m.u;t.v[m.u].len[slot(m.u,m.v)]=t.v[m.v].len[slot(m.v,m.u)]=max(1e-6,m.branch);}
 int refine(int rounds=12){int total=0;rebuild();double before=objective();
  for(int round=0;round<rounds;round++){
   vector<pair<int,int>>edges;for(int u=n;u<N;u++)for(int v:t.v[u].adj)if(v>u)edges.push_back({u,v});vector<Move>moves(edges.size());
   #pragma omp parallel for schedule(dynamic,8)
   for(size_t e=0;e<edges.size();e++){auto[u,v]=edges[e];int a[4],k=0;for(int x:t.v[u].adj)if(x!=v)a[k++]=x;for(int x:t.v[v].adj)if(x!=u)a[k++]=x;double d[4][4]{};for(int i=0;i<4;i++)for(int j=0;j<i;j++)d[i][j]=d[j][i]=between(a[i],i<2?u:v,a[j],j<2?u:v);double s[3]={d[0][1]+d[2][3],d[0][2]+d[1][3],d[0][3]+d[1][2]};int alt=min_element(s,s+3)-s;Move m{u,v,a[1],a[alt+1],0,0};if(alt){m.gain=.25*(s[0]-s[alt]);m.branch=.25*(s[(alt+1)%3]+s[(alt+2)%3]-2*s[alt]);}moves[e]=m;}
   sort(moves.begin(),moves.end(),[](auto&a,auto&b){if(a.gain!=b.gain)return a.gain>b.gain;return a.u<b.u;});vector<bool>used(N);Tree saved=t;int accepted=0;
   for(auto&m:moves){if(m.gain<=1e-6)break;bool conflict=used[m.u]||used[m.v];for(int x:t.v[m.u].adj)conflict|=used[x];for(int x:t.v[m.v].adj)conflict|=used[x];if(conflict)continue;apply(m);used[m.u]=used[m.v]=true;for(int x:t.v[m.u].adj)used[x]=true;for(int x:t.v[m.v].adj)used[x]=true;accepted++;}
   if(!accepted)break;rebuild();double after=objective();if(after>before+1e-5){t=saved;apply(moves[0]);rebuild();after=objective();accepted=1;}if(after>before+1e-5){t=move(saved);rebuild();break;}before=after;total+=accepted;
  }return total;
 }
};
