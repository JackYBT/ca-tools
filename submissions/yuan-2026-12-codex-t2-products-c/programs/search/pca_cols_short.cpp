#include <algorithm>
#include <chrono>
#include <cstdint>
#include <functional>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char**argv){if(argc<2)return 2;ifstream inp(argv[1]);int v;string path;while(inp>>v>>path){vector<int>best(v);for(int&x:best)inp>>x;ifstream f(path);string line;vector<vector<int>>a;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream ss(line);vector<int>r;int x;while(ss>>x)r.push_back(x);if(!r.empty())a.push_back(r);}int n=a.size(),k=a[0].size(),nw=(n+63)/64;if(k>25)return 3;
 auto goodmask=[&](const vector<int>&rows){uint32_t m=0;for(int c=0;c<k;++c){uint32_t used=0;for(int r:rows)used|=1u<<a[r][c];if(__builtin_popcount(used)==v)m|=1u<<c;}return m;};uint32_t bgmask=goodmask(best);int bg=__builtin_popcount(bgmask);vector<uint32_t>diff(size_t(n)*n);for(int i=0;i<n;++i)for(int j=0;j<i;++j){uint32_t m=0;for(int c=0;c<k;++c)if(a[i][c]!=a[j][c])m|=1u<<c;diff[size_t(i)*n+j]=diff[size_t(j)*n+i]=m;}
 auto start=chrono::steady_clock::now();bool timed=false;uint64_t tested=0,nodes=0;int proven=bg;for(int target=bg+1;target<=k&&!timed;target=bg+1){vector<uint32_t>masks;function<void(int,int,uint32_t)>enumerate=[&](int first,int left,uint32_t mask){if(!left){masks.push_back(mask);return;}for(int c=first;c<=k-left;++c)enumerate(c+1,left-1,mask|(1u<<c));};enumerate(0,target,0);stable_sort(masks.begin(),masks.end(),[&](uint32_t x,uint32_t y){return __builtin_popcount(x&bgmask)>__builtin_popcount(y&bgmask);});bool found=false;
  for(uint32_t mask:masks){if(chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.25){timed=true;break;}++tested;int col=__builtin_ctz(mask);vector<vector<uint64_t>>adj(n,vector<uint64_t>(nw));for(int i=0;i<n;++i)for(int j=0;j<i;++j)if((diff[size_t(i)*n+j]&mask)==mask){adj[i][j/64]|=uint64_t(1)<<(j%64);adj[j][i/64]|=uint64_t(1)<<(i%64);}
   vector<vector<uint64_t>>domains(v,vector<uint64_t>(nw));for(int i=0;i<n;++i)domains[a[i][col]][i/64]|=uint64_t(1)<<(i%64);vector<int>selected(v,-1),sol;
   function<bool(uint32_t,const vector<vector<uint64_t>>&)>dfs=[&](uint32_t remain,const vector<vector<uint64_t>>&dom){if(!remain){sol=selected;return true;}if((++nodes&1023)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.25){timed=true;return false;}int chosen=-1,mn=100000;for(int c=0;c<v;++c)if(remain>>c&1){int sz=0;for(uint64_t x:dom[c])sz+=__builtin_popcountll(x);if(!sz)return false;if(sz<mn){mn=sz;chosen=c;}}uint32_t next=remain^(1u<<chosen);for(int w=0;w<nw;++w){uint64_t bits=dom[chosen][w];while(bits){int bit=__builtin_ctzll(bits);bits&=bits-1;int r=w*64+bit;vector<vector<uint64_t>>nd=dom;bool fail=false;for(int c=0;c<v;++c)if(next>>c&1){uint64_t any=0;for(int z=0;z<nw;++z)any|=(nd[c][z]&=adj[r][z]);if(!any){fail=true;break;}}if(fail)continue;selected[chosen]=r;if(dfs(next,nd))return true;if(timed)return false;}}return false;};
   if(dfs((1u<<v)-1,domains)){best=sol;bgmask=goodmask(best);bg=__builtin_popcount(bgmask);found=true;break;}if(timed)break;
  }
  if(!found){if(!timed)proven=target-1;break;}
 }
 cout<<v<<'\t'<<n<<'\t'<<k<<'\t'<<bg<<'\t'<<path<<'\t';for(int i=0;i<v;++i)cout<<(i?",":"")<<best[i];cout<<'\t'<<tested<<'\t'<<nodes<<'\t'<<timed<<'\t'<<proven<<'\n'<<flush;
 }return 0;}
