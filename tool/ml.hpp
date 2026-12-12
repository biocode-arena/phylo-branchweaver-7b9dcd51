// BranchWeaver likelihood and topology search. All numerical routines are local.
struct EvoModel {
 int K,lo,hi,alphaidx=6; vector<double>pi,ex,eig,U,sqrtpi,basis;array<double,4>rates;string name;
 EvoModel(const ModelInput&m,int k,int l):K(k),lo(l),hi(l+m.num),pi(m.pi),ex(m.ex),name(m.name){diagonalize();}
 void diagonalize(){
  sqrtpi.resize(K);for(int i=0;i<K;i++)sqrtpi[i]=sqrt(pi[i]);
  vector<double>A(K*K);U.assign(K*K,0);double norm=0;
  for(int i=0;i<K;i++){U[i*K+i]=1;double sum=0;for(int j=0;j<K;j++)if(i!=j){A[i*K+j]=ex[i*K+j]*sqrtpi[i]*sqrtpi[j];sum+=ex[i*K+j]*pi[j];}A[i*K+i]=-sum;norm+=pi[i]*sum;}
  for(double &x:A)x/=norm;
  for(int it=0;it<100*K*K;it++){
   int p=0,q=1;double mx=0;for(int i=0;i<K;i++)for(int j=0;j<i;j++)if(abs(A[i*K+j])>mx){mx=abs(A[i*K+j]);p=i;q=j;}
   if(mx<1e-13)break;
   double ap=A[p*K+p],aq=A[q*K+q],apq=A[p*K+q];double theta=.5*atan2(2*apq,aq-ap),c=cos(theta),s=sin(theta);
   // Columns p and q are rotated by [[c,s],[-s,c]].
   for(int i=0;i<K;i++)if(i!=p&&i!=q){double x=A[i*K+p],y=A[i*K+q];A[i*K+p]=A[p*K+i]=c*x-s*y;A[i*K+q]=A[q*K+i]=s*x+c*y;}
   A[p*K+p]=c*c*ap+s*s*aq-2*c*s*apq;A[q*K+q]=s*s*ap+c*c*aq+2*c*s*apq;A[p*K+q]=A[q*K+p]=0;
   for(int i=0;i<K;i++){double x=U[i*K+p],y=U[i*K+q];U[i*K+p]=c*x-s*y;U[i*K+q]=s*x+c*y;}
  }
  eig.resize(K);for(int i=0;i<K;i++)eig[i]=min(0.,A[i*K+i]);basis.resize(K*K);for(int h=0;h<K;h++)for(int k=0;k<K;k++)basis[h*K+k]=sqrtpi[k]*U[k*K+h];
 }
 void matrix(double t,double*P)const{
  for(int r=0;r<4;r++){double ee[20];for(int h=0;h<K;h++)ee[h]=exp(eig[h]*rates[r]*t);
   for(int i=0;i<K;i++)for(int j=0;j<K;j++){double z=0;for(int h=0;h<K;h++)z+=U[i*K+h]*U[j*K+h]*ee[h];P[(r*K+i)*K+j]=max(0.,z*sqrtpi[j]/sqrtpi[i]);}
  }
 }
};
struct Message {vector<float>x;vector<double>scale;};
struct Coeff {vector<double>c,offset;};
struct Optimum {double t,ll;};
struct SwapCandidate {int u=-1,v=-1,alt=0;array<int,4>nodes{};array<double,5>lens{};vector<array<double,5>>partitionLens;double gain=0;};
struct SprCandidate {int r=-1,p=-1,x=-1,y=-1;array<double,3>lens{};double gain=0;};
struct StageTimer {double&total;chrono::steady_clock::time_point start=chrono::steady_clock::now();StageTimer(double&t):total(t){}~StageTimer(){total+=chrono::duration<double>(chrono::steady_clock::now()-start).count();}};
struct Likelihood {
 const Data&d;Tree&t;int K,S,N,R;vector<EvoModel>models;vector<int>siteModel,siteCategory;vector<Message>msg;vector<double>partlen,transitions;vector<int>edgeIndex;bool proteinSelected=false;
 chrono::steady_clock::time_point started=chrono::steady_clock::now();
 double branchSeconds=0,nniSeconds=0,sprSeconds=0,rebuildSeconds=0,alphaSeconds=0,exchangeSeconds=0;
 double seconds()const{return chrono::duration<double>(chrono::steady_clock::now()-started).count();}
 bool nearingLimit(double reserve=120.)const{return seconds()>2700.-reserve;}
 Likelihood(const Data&dd,Tree&tt):d(dd),t(tt),K(d.K),S(d.S),N(t.v.size()),R(d.catMode?1:4),siteModel(S),siteCategory(S,2),msg(3*N){
  int lo=0;for(auto &m:d.models){models.emplace_back(m,K,lo);lo+=m.num;}
  for(int p=0;p<(int)models.size();p++){auto &m=models[p];m.rates=d.rategrid[m.alphaidx];for(int s=m.lo;s<m.hi;s++)siteModel[s]=p;}
  partlen.resize((size_t)3*N*models.size());for(int a=0;a<N;a++)for(int z=0;z<(int)t.v[a].adj.size();z++)for(size_t p=0;p<models.size();p++)partlen[((size_t)3*a+z)*models.size()+p]=t.v[a].len[z];
  for(int a=0;a<N;a++)for(int z=0;z<(int)t.v[a].adj.size();z++){auto &m=msg[3*a+z];m.x.resize((size_t)S*R*K);m.scale.resize((size_t)S*R);}
  for(int a=0;a<d.n;a++){Message&m=msg[3*a];for(int s=0;s<S;s++){int state=d.pat[(size_t)a*S+s];uint32_t mask=(1u<<K)-1;if(state<K)mask=1u<<state;else if(K==4&&state<14){const int masks[]={5,10,6,9,12,3,14,13,11,7};mask=masks[state-4];}else if(K==20&&state<23){const uint32_t masks[]={(1u<<2)|(1u<<3),(1u<<5)|(1u<<6),(1u<<9)|(1u<<10)};mask=masks[state-20];}for(int r=0;r<R;r++)for(int k=0;k<K;k++)m.x[((size_t)s*R+r)*K+k]=(mask>>k)&1;}}
 }
 int slot(int a,int b)const{for(int i=0;i<(int)t.v[a].adj.size();i++)if(t.v[a].adj[i]==b)return i;throw runtime_error("Missing tree edge");}
 Message&get(int a,int b){return msg[3*a+slot(a,b)];}
 double length(int a,int b)const{return t.v[a].len[slot(a,b)];}
 double partLength(int a,int b,int p)const{return partlen[((size_t)3*a+slot(a,b))*models.size()+p];}
 void setlength(int a,int b,double x){int az=slot(a,b),bz=slot(b,a);t.v[a].len[az]=x;t.v[b].len[bz]=x;for(size_t p=0;p<models.size();p++)partlen[((size_t)3*a+az)*models.size()+p]=partlen[((size_t)3*b+bz)*models.size()+p]=x;}
 void setPartLength(int a,int b,int p,double x){int az=slot(a,b),bz=slot(b,a);partlen[((size_t)3*a+az)*models.size()+p]=partlen[((size_t)3*b+bz)*models.size()+p]=x;double mean=0;for(size_t q=0;q<models.size();q++)mean+=partlen[((size_t)3*a+az)*models.size()+q];mean/=models.size();t.v[a].len[az]=t.v[b].len[bz]=mean;}
 vector<double>matrices(double len)const{vector<double>P((size_t)models.size()*4*K*K);for(size_t i=0;i<models.size();i++)models[i].matrix(len,&P[i*4*K*K]);return P;}
 vector<double>edgeMatrices(int a,int b)const{vector<double>P((size_t)models.size()*4*K*K);for(size_t i=0;i<models.size();i++)models[i].matrix(partLength(a,b,i),&P[i*4*K*K]);return P;}
 void syncLengths(){for(int a=0;a<N;a++)for(int z=0;z<(int)t.v[a].adj.size();z++)for(size_t p=0;p<models.size();p++)partlen[((size_t)3*a+z)*models.size()+p]=t.v[a].len[z];}
 void syncMeanLengths(){for(int a=0;a<N;a++)for(int z=0;z<(int)t.v[a].adj.size();z++){double sum=0;for(size_t p=0;p<models.size();p++)sum+=partlen[((size_t)3*a+z)*models.size()+p];t.v[a].len[z]=sum/models.size();}}
 void mergeRange(int a,int b,const double*P,const double*Q,int begin,int end){
  if(a<d.n)return;int kids[2],q=0;for(int x:t.v[a].adj)if(x!=b)kids[q++]=x;if(q!=2)throw runtime_error("Nonbinary internal node");
  const auto&A=get(kids[0],a);const auto&B=get(kids[1],a);auto&C=get(a,b);
  for(int s=begin;s<end;s++){
   int m=siteModel[s];
   for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;const float*x=&A.x[at],*y=&B.x[at];const double*pa=&P[((size_t)m*4+(R==1?siteCategory[s]:r))*K*K],*pb=&Q[((size_t)m*4+(R==1?siteCategory[s]:r))*K*K];double vals[20],mx=0;
    for(int i=0;i<K;i++){double u=0,v=0;
    #pragma omp simd reduction(+:u,v)
    for(int j=0;j<K;j++){u+=pa[i*K+j]*x[j];v+=pb[i*K+j]*y[j];}vals[i]=u*v;mx=max(mx,vals[i]);}
    mx=max(1e-100,mx);for(int i=0;i<K;i++)C.x[at+i]=vals[i]/mx;C.scale[(size_t)s*R+r]=A.scale[(size_t)s*R+r]+B.scale[(size_t)s*R+r]+log(mx);
   }
  }
 }
 void merge(int a,int b){
  if(a<d.n)return;int kids[2],q=0;for(int x:t.v[a].adj)if(x!=b)kids[q++]=x;auto P=edgeMatrices(a,kids[0]);auto Q=edgeMatrices(a,kids[1]);
  #pragma omp parallel if(S>1024 && !omp_in_parallel())
  {int nt=omp_get_num_threads(),tid=omp_get_thread_num();mergeRange(a,b,P.data(),Q.data(),S*tid/nt,S*(tid+1)/nt);}
 }
 void rebuild(){
  StageTimer timer(rebuildSeconds);
  int root=d.n;vector<int>parent(N,-1),order{root};parent[root]=root;
  for(size_t i=0;i<order.size();i++){int a=order[i];for(int b:t.v[a].adj)if(b!=parent[a]){parent[b]=a;order.push_back(b);}}
  size_t stride=models.size()*4*K*K;
  if((size_t)(N-1)*stride*sizeof(double)<=256ull*1024*1024&&!getenv("BRANCHWEAVER_NODE_PRUNING")){
   vector<pair<int,int>>edges;edgeIndex.resize(3*N);for(int a=0;a<N;a++)for(int b:t.v[a].adj)if(b>a){int id=edges.size();edges.push_back({a,b});edgeIndex[3*a+slot(a,b)]=edgeIndex[3*b+slot(b,a)]=id;}
   transitions.resize(edges.size()*stride);
   #pragma omp parallel for schedule(static) if(edges.size()>32)
   for(size_t e=0;e<edges.size();e++){auto[a,b]=edges[e];for(size_t p=0;p<models.size();p++)models[p].matrix(partLength(a,b,p),&transitions[e*stride+p*4*K*K]);}
   #pragma omp parallel if(S>64)
   {int nt=omp_get_num_threads(),tid=omp_get_thread_num(),begin=S*tid/nt,end=S*(tid+1)/nt;
    auto fill=[&](int a,int b){if(a<d.n)return;const double*mat[2];int q=0;for(int x:t.v[a].adj)if(x!=b)mat[q++]=&transitions[(size_t)edgeIndex[3*a+slot(a,x)]*stride];mergeRange(a,b,mat[0],mat[1],begin,end);};
    for(int i=(int)order.size()-1;i>0;i--)fill(order[i],parent[order[i]]);
    for(int a:order)for(int b:t.v[a].adj)if(parent[b]==a)fill(a,b);
   }
  }else{
   for(int i=(int)order.size()-1;i>0;i--)merge(order[i],parent[order[i]]);
   for(int a:order)for(int b:t.v[a].adj)if(parent[b]==a)merge(a,b);
  }
 }
 Coeff coefficients(const vector<float>&A,const vector<float>&B,const vector<double>&sc)const{
  Coeff c;c.c.resize((size_t)S*R*K);c.offset.resize(S);
  #pragma omp parallel for schedule(static) if(S>2048 && !omp_in_parallel())
  for(int s=0;s<S;s++){const auto&m=models[siteModel[s]];double mx=-1e300;for(int r=0;r<R;r++)mx=max(mx,sc[(size_t)s*R+r]);c.offset[s]=mx-log(double(R));
   for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;double scale=exp(sc[(size_t)s*R+r]-mx);for(int h=0;h<K;h++){double u=0,v=0;
    #pragma omp simd reduction(+:u,v)
    for(int k=0;k<K;k++){double z=m.basis[h*K+k];u+=A[at+k]*z;v+=B[at+k]*z;}c.c[at+h]=u*v*scale;}}
  }return c;
 }
 Coeff coefficients(const Message&A,const Message&B)const{vector<double>sc((size_t)S*R);for(size_t i=0;i<sc.size();i++)sc[i]=A.scale[i]+B.scale[i];return coefficients(A.x,B.x,sc);}
 array<double,3>evaluate(const Coeff&c,double t,bool derivatives=true,vector<double>*byModel=nullptr,int only=-1)const{
  vector<double>e((only<0?models.size():1)*4*K),g(e.size()),h(e.size());
  for(size_t p=(only<0?0:only);p<(only<0?models.size():(size_t)only+1);p++)for(int r=0;r<4;r++)for(int k=0;k<K;k++){size_t i=((only<0?p:0)*4+r)*K+k;double v=models[p].eig[k]*models[p].rates[r];e[i]=exp(t*v);g[i]=v*e[i];h[i]=v*g[i];}
  double ll=0,dl=0,ddl=0;
  if(byModel)byModel->assign(models.size(),0);
  #pragma omp parallel for schedule(static) reduction(+:ll,dl,ddl) if(S>4096 && only<0 && !byModel && !omp_in_parallel())
  for(int s=(only<0?0:models[only].lo);s<(only<0?S:models[only].hi);s++){int p=siteModel[s];double z=0,z1=0,z2=0;const double*cc=&c.c[(size_t)s*R*K];int cat=R==1?siteCategory[s]:0;size_t ep=only<0?p:0;const double*ee=&e[(ep*4+cat)*K],*gg=&g[(ep*4+cat)*K],*hh=&h[(ep*4+cat)*K];for(int i=0;i<R*K;i++){z+=cc[i]*ee[i];if(derivatives){z1+=cc[i]*gg[i];z2+=cc[i]*hh[i];}}z=max(1e-280,z);double w=d.weight[s],v=w*(log(z)+c.offset[s]);ll+=v;if(byModel)(*byModel)[p]+=v;if(derivatives){double a=z1/z;dl+=w*a;ddl+=w*(z2/z-a*a);}}
  return {ll,dl,ddl};
 }
 Optimum optimize(const Coeff&c,double initial,int maxiter=12,int only=-1)const{
  double x=clamp(initial,1e-6,10.),lo=1e-6,hi=10.;auto e=evaluate(c,x,true,nullptr,only);double best=e[0];
  for(int it=0;it<maxiter;it++){
   if(abs(e[1])<1e-5)break;if(e[1]>0)lo=x;else hi=x;
   double nx=e[2]<-1e-9?x-e[1]/e[2]:(e[1]>0?x*2+.02:x*.5);
   if(nx<=lo||nx>=hi||!isfinite(nx))nx=e[1]>0?min(hi,(x*2+.02)):max(lo,x*.5);
   nx=clamp(nx,lo,hi);if(abs(nx-x)<1e-7*(1+x))break;auto en=evaluate(c,nx,true,nullptr,only);
   for(int bt=0;en[0]<e[0]-1e-7&&bt<8;bt++){nx=.5*(nx+x);en=evaluate(c,nx,true,nullptr,only);}
   if(en[0]<e[0]-1e-7)break;double change=en[0]-e[0];x=nx;e=en;best=e[0];if(change<1e-7)break;
  }return{x,best};
 }
 double loglik(vector<double>*byModel=nullptr){int a=d.n,b=t.v[a].adj[0];auto c=coefficients(get(a,b),get(b,a));if(models.size()==1)return evaluate(c,length(a,b),false,byModel)[0];double sum=0;if(byModel)byModel->resize(models.size());for(size_t p=0;p<models.size();p++){double ll=evaluate(c,partLength(a,b,p),false,nullptr,p)[0];sum+=ll;if(byModel)(*byModel)[p]=ll;}return sum;}
 vector<double>siteLoglik(){
  int a=d.n,b=t.v[a].adj[0];auto c=coefficients(get(a,b),get(b,a));vector<double>values(S);vector<double>e(models.size()*4*K);
  for(size_t p=0;p<models.size();p++)for(int r=0;r<4;r++)for(int k=0;k<K;k++)e[(p*4+r)*K+k]=exp(partLength(a,b,p)*models[p].rates[r]*models[p].eig[k]);
  for(int s=0;s<S;s++){double z=0;for(int r=0;r<R;r++){int cat=R==1?siteCategory[s]:r;for(int k=0;k<K;k++)z+=c.c[((size_t)s*R+r)*K+k]*e[((size_t)siteModel[s]*4+cat)*K+k];}values[s]=log(max(1e-280,z))+c.offset[s];}return values;
 }
 void fitSiteCategories(){
  if(R!=1||nearingLimit())return;auto original=siteCategory;vector<int>chosen=original;vector<double>best=siteLoglik();
  for(int r=0;r<4;r++){fill(siteCategory.begin(),siteCategory.end(),r);rebuild();auto values=siteLoglik();for(int s=0;s<S;s++)if(values[s]>best[s]){best[s]=values[s];chosen[s]=r;}}
  siteCategory=move(chosen);rebuild();array<double,4>counts{};for(int s=0;s<S;s++)counts[siteCategory[s]]+=d.weight[s];cerr<<"Site-rate categories:";for(double x:counts)cerr<<" "<<x;cerr<<"\n";
 }
 double branches(int passes=1){
  StageTimer timer(branchSeconds);
  for(int pass=0;pass<passes;pass++){
   if(nearingLimit(30.))break;
   function<void(int,int)>walk=[&](int a,int p){for(int b:t.v[a].adj)if(b!=p){merge(a,b);auto c=coefficients(get(a,b),get(b,a));for(size_t m=0;m<models.size();m++){auto opt=optimize(c,partLength(a,b,m),10,m);setPartLength(a,b,m,opt.t);}walk(b,a);}if(p>=0)merge(a,p);};walk(d.n,-1);
  }rebuild();return loglik();
 }
 void propagate(const Message&A,double t,vector<float>&out)const{
  auto P=matrices(t);out.resize((size_t)S*R*K);
  for(int s=0;s<S;s++)for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;const float*x=&A.x[at];const double*pa=&P[((size_t)siteModel[s]*4+(R==1?siteCategory[s]:r))*K*K];for(int i=0;i<K;i++){double v=0;
   #pragma omp simd reduction(+:v)
   for(int j=0;j<K;j++)v+=pa[i*K+j]*x[j];out[at+i]=v;}}
 }
 void propagateRaw(const vector<float>&A,double t,vector<float>&out)const{
  auto P=matrices(t);out.resize((size_t)S*R*K);
  for(int s=0;s<S;s++)for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;const float*x=&A[at];const double*pa=&P[((size_t)siteModel[s]*4+(R==1?siteCategory[s]:r))*K*K];for(int i=0;i<K;i++){double v=0;
   #pragma omp simd reduction(+:v)
   for(int j=0;j<K;j++)v+=pa[i*K+j]*x[j];out[at+i]=v;}}
 }
 Message combine(const Message&A,double ta,const Message&B,double tb)const{
  Message out;vector<float>x,y;propagate(A,ta,x);propagate(B,tb,y);out.x.resize(x.size());out.scale.resize((size_t)S*R);
  for(int s=0;s<S;s++)for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;double mx=0;for(int k=0;k<K;k++)mx=max(mx,double(x[at+k])*y[at+k]);mx=max(mx,1e-100);for(int k=0;k<K;k++)out.x[at+k]=double(x[at+k])*y[at+k]/mx;out.scale[(size_t)s*R+r]=A.scale[(size_t)s*R+r]+B.scale[(size_t)s*R+r]+log(mx);}return out;
 }
 double tripod(const array<const Message*,3>&raw,array<double,3>&lens,int rounds)const{
  array<vector<float>,3>x;for(int i=0;i<3;i++)propagate(*raw[i],lens[i],x[i]);vector<float>other((size_t)S*R*K);vector<double>sc((size_t)S*R);for(size_t i=0;i<sc.size();i++)for(int k=0;k<3;k++)sc[i]+=raw[k]->scale[i];
  double ll=0;for(int round=0;round<=rounds;round++)for(int edge=0;edge<(round==0?1:3);edge++){int a=(edge+1)%3,b=(edge+2)%3;for(size_t i=0;i<other.size();i++)other[i]=x[a][i]*x[b][i];auto c=coefficients(raw[edge]->x,other,sc);auto opt=optimize(c,lens[edge],round==0?5:8);lens[edge]=opt.t;ll=opt.ll;propagate(*raw[edge],lens[edge],x[edge]);}return ll;
 }
 SprCandidate sprCandidate(int r,int p,double baseline,int radius)const{
  SprCandidate best;best.r=r;best.p=p;const Message&prune=msg[3*r+slot(r,p)];int adj[2],q=0;for(int x:t.v[p].adj)if(x!=r)adj[q++]=x;
  if(q!=2)return best;
  function<void(int,int,const Message&,double,int)>walk=[&](int x,int prev,const Message&outside,double incoming,int depth){
   if(x<d.n||depth>radius)return;
   int kids[2],nk=0;for(int y:t.v[x].adj)if(y!=prev)kids[nk++]=y;if(nk!=2)return;
   for(int side=0;side<2;side++){int y=kids[side],z=kids[1-side];const Message&sideMsg=msg[3*z+slot(z,x)];Message left=combine(outside,incoming,sideMsg,length(z,x));const Message&right=msg[3*y+slot(y,x)];
    array<const Message*,3>raw{&prune,&left,&right};double len=length(x,y);array<double,3>lens{length(r,p),len*.5,len*.5};double ll=tripod(raw,lens,0);
    if(ll>baseline-8.)ll=tripod(raw,lens,1);
    if(ll>baseline+best.gain+.01){best.x=x;best.y=y;best.lens=lens;best.gain=ll-baseline;}
    if(depth<radius)walk(y,x,left,len,depth+1);
   }
  };
  double joined=length(p,adj[0])+length(p,adj[1]);for(int side=0;side<2;side++){int a=adj[side],b=adj[1-side];const Message&outside=msg[3*a+slot(a,p)];walk(b,p,outside,joined,1);}return best;
 }
 int spr(int radius,int rounds){
  StageTimer timer(sprSeconds);
  int total=0;
  for(int round=0;round<rounds;round++){
   if(nearingLimit())break;
   double base=loglik();vector<pair<int,int>>cuts;for(int p=d.n;p<N;p++)for(int r:t.v[p].adj)cuts.push_back({r,p});vector<SprCandidate>results(cuts.size());
   #pragma omp parallel for schedule(dynamic,1)
   for(size_t i=0;i<cuts.size();i++)if(!nearingLimit())results[i]=sprCandidate(cuts[i].first,cuts[i].second,base,radius);
   auto it=max_element(results.begin(),results.end(),[](auto&a,auto&b){return a.gain<b.gain;});if(it==results.end()||it->gain<.01)break;auto c=*it;
   Tree save=t;int r=c.r,p=c.p,x=c.x,y=c.y;int adj[2],q=0;for(int z:t.v[p].adj)if(z!=r)adj[q++]=z;int a=adj[0],b=adj[1];double len=length(a,p)+length(b,p);int ap=slot(a,p),bp=slot(b,p),xy=slot(x,y),yx=slot(y,x),rp=slot(r,p);
   t.v[a].adj[ap]=b;t.v[a].len[ap]=len;t.v[b].adj[bp]=a;t.v[b].len[bp]=len;t.v[x].adj[xy]=p;t.v[x].len[xy]=c.lens[1];t.v[y].adj[yx]=p;t.v[y].len[yx]=c.lens[2];t.v[r].len[rp]=c.lens[0];t.v[p].adj={r,x,y};t.v[p].len={c.lens[0],c.lens[1],c.lens[2]};
   syncLengths();rebuild();double ll=branches(1);if(ll<base-.05){t=move(save);syncLengths();rebuild();cerr<<"Rejected interacting SPR move\n";break;}total++;cerr<<"SPR "<<round+1<<": gain "<<ll-base<<", logL "<<ll<<"\n";
  }return total;
 }
 double quartet(const array<const Message*,4>&raw,array<double,5>&lens,int rounds)const{
  array<vector<float>,4>x;for(int k=0;k<4;k++)propagate(*raw[k],lens[k],x[k]);vector<float>A((size_t)S*R*K),B(A.size()),other;vector<double>sc((size_t)S*R);
  for(size_t i=0;i<sc.size();i++)for(int k=0;k<4;k++)sc[i]+=raw[k]->scale[i];
  auto central=[&](){for(size_t i=0;i<A.size();i++){A[i]=x[0][i]*x[1][i];B[i]=x[2][i]*x[3][i];}auto c=coefficients(A,B,sc);auto opt=optimize(c,lens[4],10);lens[4]=opt.t;return opt.ll;};
  double ll=central();
  for(int round=0;round<rounds;round++){
   for(int edge=0;edge<4;edge++){
    int mate=edge^1,o=(edge<2?2:0);for(size_t i=0;i<A.size();i++)A[i]=x[o][i]*x[o+1][i];propagateRaw(A,lens[4],other);for(size_t i=0;i<A.size();i++)B[i]=other[i]*x[mate][i];auto c=coefficients(raw[edge]->x,B,sc);auto opt=optimize(c,lens[edge],8);lens[edge]=opt.t;propagate(*raw[edge],lens[edge],x[edge]);
   }ll=central();
  }return ll;
 }
 void propagateParts(const vector<float>&A,const vector<array<double,5>>&lens,int edge,vector<float>&out)const{
  vector<double>P(models.size()*4*K*K);for(size_t p=0;p<models.size();p++)models[p].matrix(lens[p][edge],&P[p*4*K*K]);out.resize((size_t)S*R*K);
  for(int s=0;s<S;s++)for(int r=0;r<R;r++){size_t at=((size_t)s*R+r)*K;const double*pp=&P[((size_t)siteModel[s]*4+(R==1?siteCategory[s]:r))*K*K];for(int i=0;i<K;i++){double v=0;
   #pragma omp simd reduction(+:v)
   for(int j=0;j<K;j++)v+=pp[i*K+j]*A[at+j];out[at+i]=v;}}
 }
 vector<double>quartetParts(const array<const Message*,4>&raw,vector<array<double,5>>&lens,int rounds)const{
  array<vector<float>,4>x;for(int k=0;k<4;k++)propagateParts(raw[k]->x,lens,k,x[k]);vector<float>A((size_t)S*R*K),B(A.size()),other;vector<double>sc((size_t)S*R),ll(models.size());
  for(size_t i=0;i<sc.size();i++)for(int k=0;k<4;k++)sc[i]+=raw[k]->scale[i];
  auto central=[&](){for(size_t i=0;i<A.size();i++){A[i]=x[0][i]*x[1][i];B[i]=x[2][i]*x[3][i];}auto c=coefficients(A,B,sc);for(size_t p=0;p<models.size();p++){auto opt=optimize(c,lens[p][4],10,p);lens[p][4]=opt.t;ll[p]=opt.ll;}};central();
  for(int round=0;round<rounds;round++){
   for(int edge=0;edge<4;edge++){int mate=edge^1,o=edge<2?2:0;for(size_t i=0;i<A.size();i++)A[i]=x[o][i]*x[o+1][i];propagateParts(A,lens,4,other);for(size_t i=0;i<A.size();i++)B[i]=other[i]*x[mate][i];auto c=coefficients(raw[edge]->x,B,sc);for(size_t p=0;p<models.size();p++){auto opt=optimize(c,lens[p][edge],8,p);lens[p][edge]=opt.t;}propagateParts(raw[edge]->x,lens,edge,x[edge]);}central();
  }return ll;
 }
 SwapCandidate partitionCandidate(int u,int v,bool thorough)const{
  SwapCandidate res;res.u=u;res.v=v;array<int,4>nodes;int at=0;for(int x:t.v[u].adj)if(x!=v)nodes[at++]=x;for(int x:t.v[v].adj)if(x!=u)nodes[at++]=x;
  array<const Message*,4>raw;vector<array<double,5>>original(models.size());for(int i=0;i<4;i++){int parent=i<2?u:v;raw[i]=&msg[3*nodes[i]+slot(nodes[i],parent)];for(size_t p=0;p<models.size();p++)original[p][i]=partLength(nodes[i],parent,p);}for(size_t p=0;p<models.size();p++)original[p][4]=partLength(u,v,p);
  array<vector<double>,3>ll;array<vector<array<double,5>>,3>lens;array<array<int,4>,3>nd;
  for(int alt=0;alt<3;alt++){auto r=raw;lens[alt]=original;nd[alt]=nodes;if(alt){swap(r[1],r[alt+1]);swap(nd[alt][1],nd[alt][alt+1]);for(auto &l:lens[alt]){swap(l[1],l[alt+1]);l[4]=min(.1,l[4]);}}ll[alt]=quartetParts(r,lens[alt],thorough?2:1);}
  array<double,3>score{};for(size_t p=0;p<models.size();p++){double mx=max({ll[0][p],ll[1][p],ll[2][p]}),z=0;array<double,3>prob;for(int a=0;a<3;a++){prob[a]=exp(ll[a][p]-mx);z+=prob[a];}for(int a=0;a<3;a++)score[a]+=prob[a]/z;}
  int alt=max_element(score.begin(),score.end())-score.begin();if(alt&&score[alt]>score[0]+.05){res.alt=alt;res.gain=score[alt]-score[0];res.nodes=nd[alt];res.partitionLens=move(lens[alt]);}return res;
 }
 SwapCandidate candidate(int u,int v,bool thorough)const{
  if(models.size()>1)return partitionCandidate(u,v,thorough);
  SwapCandidate res;res.u=u;res.v=v;array<int,4>nodes;int at=0;for(int x:t.v[u].adj)if(x!=v)nodes[at++]=x;for(int x:t.v[v].adj)if(x!=u)nodes[at++]=x;
  array<const Message*,4>raw;array<double,5>lens;for(int i=0;i<4;i++){int p=i<2?u:v;raw[i]=&msg[3*nodes[i]+slot(nodes[i],p)];lens[i]=length(nodes[i],p);}lens[4]=length(u,v);
  auto baseLens=lens;double base=quartet(raw,baseLens,thorough?2:1),best=base;res.nodes=nodes;res.lens=baseLens;
  for(int alt=1;alt<=2;alt++){int swapidx=alt+1;auto r=raw;auto l=lens;auto nd=nodes;swap(r[1],r[swapidx]);swap(l[1],l[swapidx]);swap(nd[1],nd[swapidx]);l[4]=min(l[4],.1);double ll=quartet(r,l,0);
   if(thorough||ll>base-5.)ll=quartet(r,l,thorough?2:1);
   if(ll>best+1e-4){best=ll;res.alt=alt;res.nodes=nd;res.lens=l;res.gain=ll-base;}
  }return res;
 }
 void applySwap(const SwapCandidate&c){
  int u=c.u,v=c.v;array<int,4>old;int k=0;for(int x:t.v[u].adj)if(x!=v)old[k++]=x;for(int x:t.v[v].adj)if(x!=u)old[k++]=x;
  int x=old[1],y=old[c.alt+1],ux=slot(u,x),vy=slot(v,y),xu=slot(x,u),yv=slot(y,v);t.v[u].adj[ux]=y;t.v[v].adj[vy]=x;t.v[x].adj[xu]=v;t.v[y].adj[yv]=u;
  if(c.partitionLens.empty()){for(int i=0;i<4;i++)setlength(c.nodes[i],i<2?u:v,c.lens[i]);setlength(u,v,c.lens[4]);}else{for(size_t p=0;p<models.size();p++){for(int i=0;i<4;i++)setPartLength(c.nodes[i],i<2?u:v,p,c.partitionLens[p][i]);setPartLength(u,v,p,c.partitionLens[p][4]);}}
 }
 int nni(bool thorough){
  StageTimer timer(nniSeconds);
  double before=models.size()==1?loglik():0;Tree saved=t;auto savedlens=partlen;
  vector<pair<int,int>>edges;for(int a=d.n;a<N;a++)for(int b:t.v[a].adj)if(b>a&&b>=d.n)edges.push_back({a,b});vector<SwapCandidate>cand(edges.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(size_t i=0;i<edges.size();i++)if(!nearingLimit(90.))cand[i]=candidate(edges[i].first,edges[i].second,thorough);
  sort(cand.begin(),cand.end(),[](const auto&a,const auto&b){if(a.gain!=b.gain)return a.gain>b.gain;return a.u<b.u;});vector<bool>used(N);int changes=0;
  for(auto &c:cand){if(c.alt==0||c.gain<1e-3)continue;int u=c.u,v=c.v;bool bad=used[u]||used[v];for(int x:t.v[u].adj)bad=bad||used[x];for(int x:t.v[v].adj)bad=bad||used[x];if(bad)continue;
   applySwap(c);used[u]=used[v]=true;for(int z:t.v[u].adj)used[z]=true;for(int z:t.v[v].adj)used[z]=true;changes++;
  }
  rebuild();if(changes&&models.size()==1&&loglik()<before-.001){t=saved;partlen=savedlens;applySwap(cand[0]);rebuild();changes=1;if(loglik()<before-.001){t=move(saved);partlen=move(savedlens);rebuild();changes=0;}}return changes;
 }
 void fitAlpha(bool wide){
  StageTimer timer(alphaSeconds);
  vector<int>old;for(auto&m:models)old.push_back(m.alphaidx);vector<double>best;loglik(&best);vector<int>win=old;
  for(int a=0;a<(int)d.alpha.size();a++){
   if(nearingLimit())break;
   bool any=false;for(size_t p=0;p<models.size();p++){int idx=(wide||abs(a-old[p])<=2)?a:old[p];models[p].rates=d.rategrid[idx];any|=idx!=old[p];}if(!any)continue;
   rebuild();vector<double>ll;loglik(&ll);for(size_t p=0;p<models.size();p++)if((wide||abs(a-old[p])<=2)&&ll[p]>best[p]){best[p]=ll[p];win[p]=a;}
  }
  for(size_t p=0;p<models.size();p++){models[p].alphaidx=win[p];models[p].rates=d.rategrid[win[p]];}rebuild();cerr<<"Gamma shapes:";for(auto&m:models)cerr<<" "<<d.alpha[m.alphaidx];cerr<<"\n";
 }
 void fitExchange(int rounds){
  StageTimer timer(exchangeSeconds);
  if(K!=4)return;
  for(int round=0;round<rounds;round++){
   for(int i=0;i<K;i++)for(int j=0;j<i;j++){
    if(nearingLimit())return;
    vector<double>old,base;for(auto&m:models)old.push_back(m.ex[i*K+j]);loglik(&base);vector<double>best=base,chosen=old,minus,plus;
    auto probe=[&](const vector<double>&values,vector<double>&ll){for(size_t p=0;p<models.size();p++){models[p].ex[i*K+j]=models[p].ex[j*K+i]=values[p];models[p].diagonalize();}rebuild();loglik(&ll);for(size_t p=0;p<models.size();p++)if(ll[p]>best[p]){best[p]=ll[p];chosen[p]=values[p];}};
    double h=.3;vector<double>values=old;for(size_t p=0;p<models.size();p++)values[p]=old[p]*exp(-h);probe(values,minus);for(size_t p=0;p<models.size();p++)values[p]=old[p]*exp(h);probe(values,plus);
    for(size_t p=0;p<models.size();p++){double g=(plus[p]-minus[p])/(2*h),curvature=(plus[p]+minus[p]-2*base[p])/(h*h);double step=curvature<-.001?clamp(-g/curvature,-1.,1.):(g>0?.6:-.6);values[p]=clamp(old[p]*exp(step),.01,100.);}
    vector<double>ll;probe(values,ll);
    for(size_t p=0;p<models.size();p++){models[p].ex[i*K+j]=models[p].ex[j*K+i]=chosen[p];models[p].diagonalize();}rebuild();
   }branches(1);
  }
 }
 void selectProteinModel(){
  if(K!=20||proteinSelected||d.n>1000||nearingLimit(600.)||getenv("BRANCHWEAVER_LG_ONLY"))return;proteinSelected=true;auto original=models,bestmodels=models;auto originalLengths=partlen,bestLengths=partlen;vector<double>best;loglik(&best);
  for(const auto&alternative:d.proteinAlternatives){if(nearingLimit(600.))break;models=original;partlen=originalLengths;syncMeanLengths();for(auto&m:models){m.ex=alternative.second;m.name=alternative.first;m.diagonalize();}rebuild();branches(d.n<=300?2:1);if(d.n<=300){fitAlpha(false);branches(1);}vector<double>ll;loglik(&ll);
   for(size_t p=0;p<models.size();p++)if(ll[p]>best[p]){best[p]=ll[p];bestmodels[p]=models[p];for(size_t e=0;e<(size_t)3*N;e++)bestLengths[e*models.size()+p]=partlen[e*models.size()+p];}
  }models=move(bestmodels);partlen=move(bestLengths);syncMeanLengths();rebuild();cerr<<"Protein models:";for(auto&m:models)cerr<<" "<<m.name;cerr<<"\n";
 }
 vector<float>modelDistances()const{
  const auto&m=models[0];constexpr int G=256;vector<double>times(G),logs((size_t)G*K*K);vector<double>P(4*K*K);
  times[0]=1e-6;for(int g=1;g<G;g++)times[g]=exp(log(1e-4)+(g-1)*(log(10.)-log(1e-4))/(G-2));
  for(int g=0;g<G;g++){m.matrix(times[g],P.data());for(int a=0;a<K;a++)for(int b=0;b<K;b++){double prob=0;for(int r=0;r<4;r++)prob+=P[(r*K+a)*K+b];logs[(size_t)g*K*K+a*K+b]=log(max(1e-200,prob*.25*m.pi[a]));}}
  vector<float>D((size_t)d.n*d.n);
  #pragma omp parallel for schedule(dynamic,2)
  for(int i=0;i<d.n;i++)for(int j=0;j<i;j++){
   array<int,400>count{};int used=0;for(int s=0;s<d.L;s++){int a=d.seq[(size_t)i*d.L+s],b=d.seq[(size_t)j*d.L+s];if(a<K&&b<K){count[a*K+b]++;used++;}}
   double dist=3.;if(used){int lo=0,hi=G-1;while(hi-lo>2){int mid=(lo+hi)/2;double slope=0;for(int z=0;z<K*K;z++)slope+=count[z]*(logs[(size_t)(mid+1)*K*K+z]-logs[(size_t)mid*K*K+z]);if(slope>0)lo=mid;else hi=mid+1;}int best=lo;double bestll=-1e300;for(int g=lo;g<=hi;g++){double ll=0;for(int z=0;z<K*K;z++)ll+=count[z]*logs[(size_t)g*K*K+z];if(ll>bestll){best=g;bestll=ll;}}dist=times[best];}D[(size_t)i*d.n+j]=D[(size_t)j*d.n+i]=dist;
  }return D;
 }
 void dumpModel()const{
  const char*path=getenv("BRANCHWEAVER_DUMP_MODEL");if(!path)return;ofstream f(path);f<<setprecision(14)<<"{\"K\":"<<K<<",\"models\":[";
  for(size_t p=0;p<models.size();p++){if(p)f<<",";auto&m=models[p];f<<"{\"pi\":[";for(int i=0;i<K;i++){if(i)f<<",";f<<m.pi[i];}f<<"],\"ex\":[";for(int i=0;i<K*K;i++){if(i)f<<",";f<<m.ex[i];}f<<"],\"rates\":[";for(int i=0;i<4;i++){if(i)f<<",";f<<m.rates[i];}f<<"]}";}f<<"]}\n";
 }
 void refine(){
  cerr<<"Likelihood: "<<S<<" patterns, "<<models.size()<<" models, "<<(R==1?"assigned site rates":"four-rate mixture")<<"\n";rebuild();cerr<<"Initial logL "<<loglik()<<"\n";
  double ll=branches(3);if(R==1){fitSiteCategories();ll=branches(2);}cerr<<"Branch logL "<<ll<<"\n";fitAlpha(true);fitSiteCategories();ll=branches(2);selectProteinModel();if(!nearingLimit()){fitExchange(2);ll=branches(2);}cerr<<"Fitted logL "<<ll<<"\n";
  int stable=0;for(int round=0;round<24&&!nearingLimit();round++){bool thorough=d.n<300||stable>0;int changes=nni(thorough);ll=branches(1);cerr<<"NNI "<<round+1<<": "<<changes<<" swaps, logL "<<ll<<"\n";if(changes==0)stable++;else stable=0;if(round==3){fitAlpha(false);fitSiteCategories();fitExchange(1);ll=branches(1);}if(stable>=2)break;}
  if(d.n<=300&&models.size()==1&&!getenv("BRANCHWEAVER_NO_SPR")){int moves=spr(4,3);if(moves){for(int i=0;i<6;i++){int changes=nni(true);ll=branches(1);if(changes==0)break;}}}
  fitAlpha(false);fitSiteCategories();ll=branches(3);cerr<<"Final logL "<<ll<<"\n";if(getenv("BRANCHWEAVER_TIMING"))cerr<<"Cumulative stage seconds (inclusive): branches "<<branchSeconds<<", NNI "<<nniSeconds<<", SPR "<<sprSeconds<<", rebuild "<<rebuildSeconds<<", alpha "<<alphaSeconds<<", exchange "<<exchangeSeconds<<"\n";
 }
};
