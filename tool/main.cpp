#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <omp.h>
using namespace std;
struct Node { vector<int> adj; vector<double> len; };
struct ModelInput {int num;vector<double>pi,ex;string name;};
struct Data {
 int n,L,K; vector<string> names; vector<pair<int,int>> parts; vector<uint8_t> seq;
 int S;bool catMode=false;vector<uint8_t>pat;vector<double>weight,alpha;vector<array<double,4>>rategrid;vector<ModelInput>models;
 vector<pair<string,vector<double>>>proteinAlternatives;
 void readFasta(const string&path,const string&modelpath);
};
#include "input.hpp"
struct Tree {
 int n; vector<Node> v;
 Tree(int n=0):n(n),v(n){}
 void add(int a,int b,double t){t=max(1e-6,t);v[a].adj.push_back(b);v[a].len.push_back(t);v[b].adj.push_back(a);v[b].len.push_back(t);}
 string newick(const vector<string>&names)const{
  auto quote=[](const string&s){string t="'";for(char c:s){t+=c;if(c=='\'')t+='\'';}return t+"'";};
  function<string(int,int)> rec=[&](int a,int p){string s;if(a<n)s=quote(names[a]);else{ s="(";bool first=true;for(size_t k=0;k<v[a].adj.size();k++){int b=v[a].adj[k];if(b==p)continue;if(!first)s+=",";first=false;s+=rec(b,a);}s+=")";}if(p>=0){double t=0;for(size_t k=0;k<v[a].adj.size();k++)if(v[a].adj[k]==p)t=v[a].len[k];ostringstream o;o<<setprecision(8)<<t;s+=":"+o.str();}return s;};
  if(n==1)return quote(names[0])+";\n";
  if(n==2){ostringstream s;s<<"("<<quote(names[0])<<":"<<v[0].len[0]/2<<","<<quote(names[1])<<":"<<v[0].len[0]/2<<");\n";return s.str();}
  return rec(n,-1)+";\n";
 }
};
#include "ml.hpp"
#include "bme.hpp"
vector<float> scalarDistances(const Data &d){
 int n=d.n,L=d.L,K=d.K;vector<float>D((size_t)n*n);
 #pragma omp parallel for schedule(dynamic,4)
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  double sum=0,w=0;
  for(auto [lo,hi]:d.parts){int used=0,diff=0,ts=0;array<double,20>f{};
   for(int s=lo;s<hi;s++){int a=d.seq[(size_t)i*L+s],b=d.seq[(size_t)j*L+s];if(a>=K||b>=K)continue;used++;f[a]++;f[b]++;if(a!=b){diff++;if(K==4&&((a==0&&b==2)||(a==2&&b==0)||(a==1&&b==3)||(a==3&&b==1)))ts++;}}
   if(used<2)continue;
   double p=(double)diff/used, dist;
   if(K==4){double q=(double)(diff-ts)/used;double x=max(.025,1-2*(double)ts/used-q),y=max(.025,1-2*q);dist=-.5*log(x)-.25*log(y);}
   else{double f2=0;for(int a=0;a<K;a++)f2+=pow(f[a]/(2*used),2);double b=max(.1,1-f2);dist=-b*log(max(.015,1-p/b));}
   sum+=dist;w++;
  }D[(size_t)i*n+j]=D[(size_t)j*n+i]=(w?sum/w:3.0);
 }return D;
}
vector<float> distances(const Data&d){
 if(getenv("BRANCHWEAVER_SCALAR_DISTANCE"))return scalarDistances(d);
 int planes=d.K==4?2:5;vector<size_t>offset{0};for(auto p:d.parts)offset.push_back(offset.back()+(p.second-p.first+63)/64);size_t words=offset.back(),stride=words*(planes+1);vector<uint64_t>bits((size_t)d.n*stride);vector<double>freq((size_t)d.n*d.parts.size()*d.K);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<d.n;i++)for(size_t p=0;p<d.parts.size();p++){int used=0;auto[lo,hi]=d.parts[p];for(int s=lo;s<hi;s++){int a=d.seq[(size_t)i*d.L+s];if(a>=d.K)continue;used++;freq[((size_t)i*d.parts.size()+p)*d.K+a]++;size_t w=offset[p]+(s-lo)/64;uint64_t b=1ull<<((s-lo)%64);bits[(size_t)i*stride+planes*words+w]|=b;for(int k=0;k<planes;k++)if((a>>k)&1)bits[(size_t)i*stride+k*words+w]|=b;}for(int k=0;k<d.K;k++)freq[((size_t)i*d.parts.size()+p)*d.K+k]/=max(1,used);}
 vector<float>D((size_t)d.n*d.n);
 #pragma omp parallel for schedule(dynamic,4)
 for(int i=0;i<d.n;i++)for(int j=0;j<i;j++){double sum=0,np=0;const uint64_t*a=&bits[(size_t)i*stride],*b=&bits[(size_t)j*stride];for(size_t p=0;p<d.parts.size();p++){int used=0,diff=0,ts=0;for(size_t w=offset[p];w<offset[p+1];w++){uint64_t valid=a[planes*words+w]&b[planes*words+w];used+=__builtin_popcountll(valid);uint64_t x=a[w]^b[w],y=a[words+w]^b[words+w],different=x|y;if(planes==5)for(int k=2;k<5;k++)different|=a[k*words+w]^b[k*words+w];diff+=__builtin_popcountll(different&valid);if(planes==2)ts+=__builtin_popcountll(y&~x&valid);}if(used<2)continue;double frac=double(diff)/used,dist;if(d.K==4){double q=double(diff-ts)/used;dist=-.5*log(max(.025,1-2.*ts/used-q))-.25*log(max(.025,1-2*q));}else{double f2=0;for(int k=0;k<d.K;k++){double f=.5*(freq[((size_t)i*d.parts.size()+p)*d.K+k]+freq[((size_t)j*d.parts.size()+p)*d.K+k]);f2+=f*f;}double den=max(.1,1-f2);dist=-den*log(max(.015,1-frac/den));}sum+=dist;np++;}D[(size_t)i*d.n+j]=D[(size_t)j*d.n+i]=np?sum/np:3.;}return D;
}
struct NearEntry {float dist;int node;};
struct NearRow {vector<NearEntry>sorted,pending;};
Tree bionj(vector<float> D,int n){
 Tree t(n);if(n<2)return t;if(n==2){t.add(0,1,D[1]);return t;}
 vector<float>V=D;vector<int>act(n),id(n);iota(act.begin(),act.end(),0);iota(id.begin(),id.end(),0);vector<double>R(n);
 bool fast=(n>=128||getenv("BRANCHWEAVER_SORTED_NJ"))&&!getenv("BRANCHWEAVER_PLAIN_NJ");vector<NearRow>near;vector<int>nodeSlot(2*n,-1);for(int i=0;i<n;i++)nodeSlot[i]=i;
 auto cmp=[](const NearEntry&a,const NearEntry&b){return a.dist<b.dist||(a.dist==b.dist&&a.node<b.node);};
 if(fast){near.resize(n);
  #pragma omp parallel for schedule(dynamic,1)
  for(int i=0;i<n;i++){auto&row=near[i].sorted;row.reserve(n-1);for(int j=0;j<n;j++)if(i!=j)row.push_back({D[(size_t)i*n+j],j});sort(row.begin(),row.end(),cmp);}
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)R[i]+=D[(size_t)i*n+j];
 while(act.size()>3){int m=act.size(),bi=-1,bj=-1;double best=1e100,rmax=-1e100;for(int i:act)rmax=max(rmax,R[i]/(m-2));
  #pragma omp parallel
  {double local=1e100;int li=-1,lj=-1;
   #pragma omp for schedule(static)
   for(int x=0;x<m;x++){int i=act[x];double ri=R[i]/(m-2);if(fast){
     auto check=[&](const NearEntry&e){int j=nodeSlot[e.node];if(j<0||j>=i)return;double q=double(e.dist)-ri-R[j]/(m-2);if(q<local||(q==local&&make_pair(i,j)<make_pair(li,lj))){local=q;li=i;lj=j;}};
     for(auto&e:near[i].pending)check(e);for(auto&e:near[i].sorted){if(double(e.dist)-ri-rmax>local)break;check(e);}
    }else{const float*row=&D[(size_t)i*n];for(int y=0;y<x;y++){int j=act[y];double q=double(row[j])-ri-R[j]/(m-2);if(q<local||(q==local&&make_pair(i,j)<make_pair(li,lj))){local=q;li=i;lj=j;}}}}
   #pragma omp critical
   {if(local<best||(local==best&&make_pair(li,lj)<make_pair(bi,bj))){best=local;bi=li;bj=lj;}}
  }
  int i=bi,j=bj;double dij=D[(size_t)i*n+j];double a=.5*(dij+(R[i]-R[j])/(m-2)),b=dij-a;double vij=V[(size_t)i*n+j],lambda=.5;
  if(vij>1e-10){double diff=0;for(int k:act)if(k!=i&&k!=j)diff+=V[(size_t)j*n+k]-V[(size_t)i*n+k];lambda=clamp(.5+diff/(2*(m-2)*vij),0.,1.);}
  int u=t.v.size();t.v.emplace_back();t.add(u,id[i],a);t.add(u,id[j],b);nodeSlot[id[i]]=nodeSlot[id[j]]=-1;nodeSlot[u]=i;id[i]=u;double ri=0;
  for(int k:act)if(k!=i&&k!=j){double oldi=D[(size_t)i*n+k],oldj=D[(size_t)j*n+k];double nd=lambda*(oldi-a)+(1-lambda)*(oldj-b);nd=max(0.,nd);double nv=lambda*V[(size_t)i*n+k]+(1-lambda)*V[(size_t)j*n+k]-lambda*(1-lambda)*vij;D[(size_t)i*n+k]=D[(size_t)k*n+i]=nd;V[(size_t)i*n+k]=V[(size_t)k*n+i]=max(0.,nv);R[k]+=nd-oldi-oldj;ri+=nd;}
  R[i]=ri;D[(size_t)i*n+i]=V[(size_t)i*n+i]=0;act.erase(find(act.begin(),act.end(),j));
  if(fast){near[i].sorted.clear();near[i].pending.clear();for(int k:act)if(k!=i){float nd=D[(size_t)i*n+k];near[i].sorted.push_back({nd,id[k]});auto&row=near[k];row.pending.push_back({nd,u});if(row.pending.size()>=32){vector<NearEntry>kept;kept.reserve(act.size());for(auto&e:row.sorted)if(nodeSlot[e.node]>=0)kept.push_back(e);vector<NearEntry>pend;for(auto&e:row.pending)if(nodeSlot[e.node]>=0)pend.push_back(e);sort(pend.begin(),pend.end(),cmp);row.sorted.clear();merge(kept.begin(),kept.end(),pend.begin(),pend.end(),back_inserter(row.sorted),cmp);row.pending.clear();}}sort(near[i].sorted.begin(),near[i].sorted.end(),cmp);}
 }
 int a=act[0],b=act[1],c=act[2],u=t.v.size();t.v.emplace_back();double ab=D[(size_t)a*n+b],ac=D[(size_t)a*n+c],bc=D[(size_t)b*n+c];t.add(u,id[a],.5*(ab+ac-bc));t.add(u,id[b],.5*(ab+bc-ac));t.add(u,id[c],.5*(ac+bc-ab));return t;
}
int main(int argc,char**argv){try{
 if(argc!=4)throw runtime_error("Expected input, output, threads");int nt=stoi(argv[3]);if(nt<1)throw runtime_error("Threads must be positive");omp_set_num_threads(nt);auto start=chrono::steady_clock::now();Data d;d.readFasta(argv[1],(filesystem::path(argv[0]).parent_path()/"lg.txt").string());auto D=distances(d);cerr<<"Distances completed\n";Tree t=bionj(D,d.n);
 if(d.n>3&&!getenv("BRANCHWEAVER_NO_BME")){BalancedRefiner bme(t,D);int changed=bme.refine();cerr<<"Balanced distance refinement: "<<changed<<" swaps\n";}vector<float>().swap(D);
 {ofstream f(argv[2]);if(!f)throw runtime_error("Cannot create output tree");f<<t.newick(d.names);}
 if(d.n>3 && !getenv("BRANCHWEAVER_DISTANCE_ONLY")){Likelihood ml(d,t);ml.started=start;ml.refine();
  if(d.n<=500&&d.models.size()==1&&!getenv("BRANCHWEAVER_SINGLE_START")&&!ml.nearingLimit(600.)){Tree best=t;auto bestmodels=ml.models;auto bestlens=ml.partlen;auto bestcats=ml.siteCategory;double bestll=ml.loglik();cerr<<"Model-distance starting tree\n";auto dm=ml.modelDistances();t=bionj(move(dm),d.n);ml.syncLengths();ml.refine();double altll=ml.loglik();if(altll<bestll){t=move(best);ml.models=move(bestmodels);ml.partlen=move(bestlens);ml.siteCategory=move(bestcats);ml.rebuild();}cerr<<"Selected logL "<<ml.loglik()<<" (previous "<<bestll<<", alternative "<<altll<<")\n";}
  ml.dumpModel();ofstream f(argv[2]);f<<t.newick(d.names);}
 cerr<<"Finished in "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" seconds\n";
 }catch(const exception&e){cerr<<"BranchWeaver error: "<<e.what()<<"\n";return 1;}return 0;}
