// FASTA and partition input, deterministic column sampling, pattern compression.
#include "rates.hpp"

static size_t likelihoodMemoryBudget(){
 const size_t gib=1024ull*1024*1024;size_t available=64*gib;
 ifstream mem("/proc/meminfo");string line;
 while(getline(mem,line))if(line.rfind("MemAvailable:",0)==0){istringstream row(line.substr(13));size_t kb;if(row>>kb)available=min(available,kb*1024);break;}
 for(auto path:{"/sys/fs/cgroup/memory.max","/sys/fs/cgroup/memory/memory.limit_in_bytes"}){ifstream f(path);string value;if(f>>value&&value!="max"){try{size_t limit=stoull(value);if(limit>0)available=min(available,limit);}catch(const exception&){}}}
 return min(8*gib,max((size_t)64*1024*1024,(size_t)(available*.5)));
}

void Data::readFasta(const string&path,const string&modelpath) {
 ifstream f(path);if(!f)throw runtime_error("Cannot read input FASTA");
 vector<string>strings;string line;unordered_set<string>seen;
 while(getline(f,line)){
  if(!line.empty()&&line.back()=='\r')line.pop_back();
  if(!line.empty()&&line[0]=='>'){
   string name=line.substr(1);if(name.empty()||!seen.insert(name).second)throw runtime_error("FASTA names must be nonempty and unique");
   names.push_back(move(name));strings.emplace_back();
  }else{
   for(unsigned char c:line)if(!isspace(c)){
    if(strings.empty())throw runtime_error("Sequence before FASTA header");
    strings.back().push_back(toupper(c));
   }
  }
 }
 n=strings.size();if(n==0)throw runtime_error("Empty FASTA");L=strings[0].size();if(L==0)throw runtime_error("Empty alignment");
 const string dnaChars="ACGTUNRYKMSWBDHVX-?.";bool dna=true;
 for(const auto&s:strings){if(s.size()!=(size_t)L)throw runtime_error("FASTA sequences must be aligned to equal lengths");for(char c:s)if(dnaChars.find(c)==string::npos)dna=false;}
 string alphabet=dna?"ACGT":"ARNDCQEGHILKMFPSTWYV";K=alphabet.size();array<uint8_t,256>lookup;lookup.fill(255);
 for(int i=0;i<K;i++)lookup[(unsigned char)alphabet[i]]=i;
 if(dna){lookup['U']=3;string a="RYSWKMBDHV";for(size_t i=0;i<a.size();i++)lookup[(unsigned char)a[i]]=4+i;}
 else {lookup['B']=20;lookup['Z']=21;lookup['J']=22;lookup['U']=4;lookup['O']=11;}
 seq.resize((size_t)n*L);for(int i=0;i<n;i++)for(int s=0;s<L;s++)seq[(size_t)i*L+s]=lookup[(unsigned char)strings[i][s]];
 vector<string>().swap(strings);
 auto tabFields=[](const string&s){vector<string>v;size_t from=0;for(;;){auto to=s.find('\t',from);v.push_back(s.substr(from,to==string::npos?to:to-from));if(to==string::npos)break;from=to+1;}return v;};
 struct Partition {string name;int lo,hi;};vector<Partition>partition;
 auto locuspath=filesystem::path(path).parent_path()/"loci.tsv";
 if(filesystem::exists(locuspath)){
  ifstream lf(locuspath);if(!getline(lf,line))throw runtime_error("Cannot read loci.tsv header");if(!line.empty()&&line.back()=='\r')line.pop_back();
  if(tabFields(line)!=vector<string>{"locus","start","end"})throw runtime_error("loci.tsv header must be locus, start, end");
  while(getline(lf,line)){
   if(!line.empty()&&line.back()=='\r')line.pop_back();if(line.find_first_not_of(" \t")==string::npos)continue;
   auto fields=tabFields(line);if(fields.size()!=3||fields[0].empty())throw runtime_error("Each locus requires a name, start, and end");
   auto integer=[](const string&s){size_t used;int x=stoi(s,&used);if(s.find_first_not_of(" \t",used)!=string::npos)throw runtime_error("Invalid locus coordinate");return x;};
   int lo=integer(fields[1])-1,hi=integer(fields[2]);if(lo<0||lo>=hi||hi>L)throw runtime_error("Locus boundaries are outside the alignment");
   partition.push_back({fields[0],lo,hi});
  }
  sort(partition.begin(),partition.end(),[](auto&a,auto&b){return a.lo<b.lo;});
  for(size_t p=1;p<partition.size();p++)if(partition[p-1].hi>partition[p].lo)throw runtime_error("Overlapping loci");
 }
 if(partition.empty())partition.push_back({"alignment",0,L});
 vector<bool>covered(L);for(auto&p:partition)for(int s=p.lo;s<p.hi;s++)covered[s]=true;
 for(int s=0;s<L;){if(covered[s]){s++;continue;}int lo=s;while(s<L&&!covered[s])s++;partition.push_back({"unannotated_"+to_string(lo+1),lo,s});}
 for(auto&p:partition)parts.push_back({p.lo,p.hi});
 vector<double>ex(K*K,1.);
 if(dna)ex[0*K+2]=ex[2*K+0]=ex[1*K+3]=ex[3*K+1]=2.;
 else {ifstream matrix(modelpath);if(!matrix)throw runtime_error("Cannot open LG model parameters");for(int i=0;i<K;i++)for(int j=0;j<i;j++){double value;if(!(matrix>>value)||value<=0)throw runtime_error("Invalid LG model parameters");ex[i*K+j]=ex[j*K+i]=value;}}
 if(!dna){for(auto item:vector<pair<string,string>>{{"WAG","wag.txt"},{"JTT-DCMut","jttdcmut.txt"}}){ifstream matrix(filesystem::path(modelpath).parent_path()/item.second);if(!matrix)throw runtime_error("Cannot open protein model parameters");vector<double>alt(K*K);for(int i=0;i<K;i++)for(int j=0;j<i;j++){double x;if(!(matrix>>x)||x<=0)throw runtime_error("Invalid protein model parameters");alt[i*K+j]=alt[j*K+i]=x;}proteinAlternatives.push_back({item.first,move(alt)});}}
 catMode=(K==20?n>=1200:n>=2500)||getenv("BRANCHWEAVER_CAT");if(getenv("BRANCHWEAVER_GAMMA"))catMode=false;
 size_t budget=likelihoodMemoryBudget();int maxsites=min((size_t)L,max((size_t)16,budget/((size_t)max(1,4*n)*(catMode?1:4)*(4*K+8))));
 maxsites=min(maxsites,n<=500?12000:n<=2000?6000:catMode?6000:3000);mt19937_64 rng(71821);vector<string>patterns;
 for(auto&p:partition){
  int num=max(1,(int)llround(double(maxsites)*(p.hi-p.lo)/L));vector<int>cols(p.hi-p.lo);iota(cols.begin(),cols.end(),p.lo);
  if((int)cols.size()>num){shuffle(cols.begin(),cols.end(),rng);cols.resize(num);sort(cols.begin(),cols.end());}
  unordered_map<string,int>found;int begin=patterns.size();double expansion=double(p.hi-p.lo)/cols.size();
  for(int s:cols){string key(n,'\0');for(int a=0;a<n;a++)key[a]=(char)seq[(size_t)a*L+s];auto it=found.find(key);if(it==found.end()){int idx=patterns.size();found.emplace(key,idx);patterns.push_back(move(key));weight.push_back(expansion);}else weight[it->second]+=expansion;}
  ModelInput model;model.num=patterns.size()-begin;model.pi.assign(K,.5);model.ex=ex;model.name=dna?"GTR":"LG";
  for(int a=0;a<n;a++)for(int s=p.lo;s<p.hi;s++){int state=seq[(size_t)a*L+s];if(state<K)model.pi[state]++;}
  double sum=accumulate(model.pi.begin(),model.pi.end(),0.);for(auto&v:model.pi)v/=sum;models.push_back(move(model));
 }
 S=patterns.size();pat.resize((size_t)n*S);for(int a=0;a<n;a++)for(int s=0;s<S;s++)pat[(size_t)a*S+s]=(uint8_t)patterns[s][a];
 for(size_t g=0;g<sizeof(gammaShapes)/sizeof(*gammaShapes);g++){alpha.push_back(gammaShapes[g]);array<double,4>r;copy(gammaMeans[g],gammaMeans[g]+4,r.begin());rategrid.push_back(r);}
 cerr<<"BranchWeaver: "<<n<<" taxa, "<<L<<" sites, "<<parts.size()<<" partitions, "<<alphabet<<"\n";
}
