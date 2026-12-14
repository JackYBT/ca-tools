// Recover and verify a complete linear-code prefix, then prune only patch rows.
// Rank-covered t-sets remain covered by the untouched prefix. All other t-sets
// are checked exactly with tuple multiplicities. A full exact check of the output follows.
#define main graph_solver_main
#include "graph_overlap_blocks.cpp"
#undef main
#include <sstream>
struct Model {int n=0,base=0;bool affine=false;std::vector<std::vector<Vector>> points;};
int main(int argc,char**argv){
 if(argc<7){std::fprintf(stderr,"Usage: prune_patch t k q INPUT OUTPUT seconds [seed]\n");return 2;}
 try{
  int t=std::atoi(argv[1]),k=std::atoi(argv[2]),q=std::atoi(argv[3]);double seconds=std::atof(argv[6]);uint64_t seed=argc>7?std::strtoull(argv[7],nullptr,10):14731;Field f(q);Rng rng(seed);
  auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
  std::ifstream in(argv[4]);if(!in)throw std::runtime_error("Cannot open parent");std::vector<std::vector<int>>rows;std::string line;
  while(std::getline(in,line)){if(line.empty()||line[0]=='#')continue;std::vector<int>r;int a;std::istringstream ss(line);if(q<=10&&line.find_first_of(" \t")==std::string::npos){for(char c:line)if(c>='0'&&c<='9')r.push_back(c-'0');}else while(ss>>a)r.push_back(a);if(r.empty())continue;if(int(r.size())!=k)throw std::runtime_error("Bad parent width");for(int v:r)if(v<0||v>=q)throw std::runtime_error("Bad symbol");rows.push_back(std::move(r));}
  int N=int(rows.size()),qt=1;for(int j=0;j<t;j++)qt*=q;if(N<qt)throw std::runtime_error("Too few rows");
  auto verify=[&](int n,bool affine,Model&answer){
   int base=affine?n*(qt-q)+q:n*(qt-1)+1;if(base>=N)return false;
   int constants=affine?q:1;for(int a=0;a<constants;a++)for(int c=0;c<k;c++)if(rows[a][c]!=a)return false;
   std::vector<std::vector<Vector>>points(n,std::vector<Vector>(k));
   for(int r=0;r<n;r++)for(int c=0;c<k;c++){
    if(affine){points[r][c][0]=1;int pw=1;for(int j=1;j<t;j++){int row=q+r*(qt-q)+(pw-1)*q;if(row>=base)return false;points[r][c][j]=rows[row][c];pw*=q;}}
    else{int pw=1;for(int j=0;j<t;j++){int row=1+r*(qt-1)+pw-1;if(row>=base)return false;points[r][c][j]=rows[row][c];pw*=q;}}
   }
   int index=constants;
   for(int r=0;r<n;r++){
    int first=affine?q:1;
    for(int code=first;code<qt;code++){
     Vector x{};int value=code;for(int j=0;j<t;j++){x[j]=value%q;value/=q;}
     for(int c=0;c<k;c++){int v=0;for(int j=0;j<t;j++)v=f.add[v][f.mul[x[j]][points[r][c][j]]];if(rows[index][c]!=v)return false;}index++;
    }
   }
   if(index!=base)throw std::runtime_error("Prefix model index bug");answer={n,base,affine,std::move(points)};return true;
  };
  Model model;int upper=std::min(16,(N-q)/(qt-q));
  for(int n=upper;n>=std::max(1,upper-2)&&model.n==0;n--){if(verify(n,true,model))break;if(verify(n,false,model))break;}
  if(!model.n){std::printf("NO_VERIFIED_LINEAR_PREFIX N=%d\n",N);return 1;}
  std::printf("VERIFIED_PREFIX n=%d base=%d patch=%d affine=%d\n",model.n,model.base,N-model.base,model.affine);std::fflush(stdout);
  auto rank=[&](int r,const TSet&s){int a[6][6]{};for(int i=0;i<t;i++)for(int j=0;j<t;j++)a[i][j]=model.points[r][s[i]][j];int rank=0;for(int c=0;c<t&&rank<t;c++){int i=rank;while(i<t&&a[i][c]==0)i++;if(i==t)continue;for(int j=c;j<t;j++)std::swap(a[i][j],a[rank][j]);int iv=f.inv[a[rank][c]];for(int j=c;j<t;j++)a[rank][j]=f.mul[a[rank][j]][iv];for(int u=rank+1;u<t;u++)if(a[u][c]){int z=a[u][c];for(int j=c;j<t;j++)a[u][j]=f.sub[a[u][j]][f.mul[z][a[rank][j]]];}rank++;}return rank;};
  std::vector<TSet>bad;TSet current{};bool aborted=false;size_t checked=0;
  std::function<void(int,int)>rec=[&](int from,int dep){
   if(aborted)return;if(dep==t){if((++checked&4095)==0&&elapsed()>seconds){aborted=true;return;}bool good=false;for(int r=0;r<model.n&&!good;r++)good=rank(r,current)==t;if(!good){bad.push_back(current);if(bad.size()>5000)aborted=true;}return;}
   for(int c=from;c<=k-(t-dep)&&!aborted;c++){current[dep]=uint16_t(c);rec(c+1,dep+1);}
  };rec(0,0);
  if(aborted){std::printf("BOUNDED_SKIP checked=%zu rank_bad=%zu sec=%.3f\n",checked,bad.size(),elapsed());return 1;}
  int U=int(bad.size()),patch=N-model.base;std::printf("RANK_SCAN sets=%zu rank_bad=%d sec=%.3f\n",checked,U,elapsed());std::fflush(stdout);
  if(1.0*U*N*t>2e9||1.0*U*qt>1e8){std::printf("BOUND_WORK_TOO_LARGE\n");return 1;}
  std::vector<uint32_t>count(size_t(U)*qt),code(size_t(patch)*U);
  for(int i=0;i<U;i++){
   if(elapsed()>seconds){std::printf("BOUNDED_SKIP counts\n");return 1;}
   for(int r=0;r<N;r++){int value=0;for(int j=0;j<t;j++)value=value*q+rows[r][bad[i][j]];count[size_t(i)*qt+value]++;if(r>=model.base)code[size_t(r-model.base)*U+i]=uint32_t(value);}
   for(int a=0;a<qt;a++)if(count[size_t(i)*qt+a]==0)throw std::runtime_error("Parent misses tuple in rank-bad set");
  }
  int best=patch;std::vector<uint8_t>bestAlive(patch,1);
  for(int restart=0;restart<8&&elapsed()<seconds;restart++){
   auto counts=count;std::vector<int>order(patch);std::iota(order.begin(),order.end(),0);for(int i=patch-1;i>0;i--)std::swap(order[i],order[rng.pick(i+1)]);
   std::vector<uint8_t>alive(patch,1);int kept=patch;
   for(int r:order){bool essential=false;for(int i=0;i<U;i++)if(counts[size_t(i)*qt+code[size_t(r)*U+i]]==1){essential=true;break;}if(essential)continue;alive[r]=0;kept--;for(int i=0;i<U;i++)counts[size_t(i)*qt+code[size_t(r)*U+i]]--;}
   if(kept<best){best=kept;bestAlive=std::move(alive);}
  }
  if(best==patch){std::printf("NO_REDUNDANT_PATCH_ROWS\n");return 1;}
  std::ofstream out(argv[5]);if(!out)throw std::runtime_error("Cannot write output");out<<"# Patch-row pruning after full linear-prefix verification and exact exceptional-set tuple counts\n";for(int r=0;r<N;r++)if(r<model.base||bestAlive[r-model.base]){for(int c=0;c<k;c++){if(c)out<<' ';out<<rows[r][c];}out<<'\n';}out.close();if(!out)throw std::runtime_error("Write failed");
  std::printf("SAVED_REQUIRES_CHECK N=%d removed=%d base=%d rank_bad=%d sec=%.3f\n",model.base+best,patch-best,model.base,U,elapsed());return 0;
 }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 2;}
}
