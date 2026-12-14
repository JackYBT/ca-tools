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
int main(int argc,char**argv){if(argc<2)return 2;ifstream inp(argv[1]);int v;string path;while(inp>>v>>path){vector<int>best(v);for(int&x:best)inp>>x;ifstream f(path);string line;vector<vector<int>>a;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;istringstream ss(line);vector<int>r;int x;while(ss>>x)r.push_back(x);if(!r.empty())a.push_back(r);}int n=a.size(),k=a[0].size(),nw=(n+63)/64;if(k>63)return 3;
 auto goodmask=[&](const vector<int>&rows){uint64_t m=0;for(int c=0;c<k;++c){uint64_t used=0;for(int r:rows)used|=uint64_t(1)<<a[r][c];if(__builtin_popcountll(used)==v)m|=uint64_t(1)<<c;}return m;};uint64_t bgmask=goodmask(best);int bg=__builtin_popcountll(bgmask);vector<uint64_t>diff(size_t(n)*n);for(int i=0;i<n;++i)for(int j=0;j<i;++j){uint64_t m=0;for(int c=0;c<k;++c)if(a[i][c]!=a[j][c])m|=uint64_t(1)<<c;diff[size_t(i)*n+j]=diff[size_t(j)*n+i]=m;}
 auto start=chrono::steady_clock::now();bool timed=false;uint64_t tested=0,nodes=0;int proven=bg;for(int target=k;target>bg&&!timed;--target){vector<uint64_t>masks;function<void(int,int,uint64_t)>enumerate=[&](int first,int left,uint64_t mask){if(!left){masks.push_back(mask);return;}for(int c=first;c<=k-left;++c)enumerate(c+1,left-1,mask|(uint64_t(1)<<c));};enumerate(0,target,0);stable_sort(masks.begin(),masks.end(),[&](uint64_t x,uint64_t y){return __builtin_popcountll(x&bgmask)>__builtin_popcountll(y&bgmask);});bool found=false;
  for(uint64_t mask:masks){if(chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.50){timed=true;break;}++tested;int col=__builtin_ctzll(mask);vector<vector<uint64_t>>adj(n,vector<uint64_t>(nw));for(int i=0;i<n;++i)for(int j=0;j<i;++j)if((diff[size_t(i)*n+j]&mask)==mask){adj[i][j/64]|=uint64_t(1)<<(j%64);adj[j][i/64]|=uint64_t(1)<<(i%64);}
   vector<vector<uint64_t>>domains(v,vector<uint64_t>(nw));for(int i=0;i<n;++i)domains[a[i][col]][i/64]|=uint64_t(1)<<(i%64);vector<int>selected(v,-1),sol;
   function<bool(uint64_t,const vector<vector<uint64_t>>&)>dfs=[&](uint64_t remain,const vector<vector<uint64_t>>&dom){if(!remain){sol=selected;return true;}if((++nodes&1023)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.50){timed=true;return false;}int chosen=-1,mn=100000;for(int c=0;c<v;++c)if(remain>>c&1){int sz=0;for(uint64_t x:dom[c])sz+=__builtin_popcountll(x);if(!sz)return false;if(sz<mn){mn=sz;chosen=c;}}uint64_t next=remain^(uint64_t(1)<<chosen);for(int w=0;w<nw;++w){uint64_t bits=dom[chosen][w];while(bits){int bit=__builtin_ctzll(bits);bits&=bits-1;int r=w*64+bit;vector<vector<uint64_t>>nd=dom;bool fail=false;for(int c=0;c<v;++c)if(next>>c&1){uint64_t any=0;for(int z=0;z<nw;++z)any|=(nd[c][z]&=adj[r][z]);if(!any){fail=true;break;}}if(fail)continue;selected[chosen]=r;if(dfs(next,nd))return true;if(timed)return false;}}return false;};
   if(dfs((uint64_t(1)<<v)-1,domains)){best=sol;bgmask=goodmask(best);bg=__builtin_popcountll(bgmask);found=true;break;}if(timed)break;
  }
  if(found){proven=bg;break;}
 }
 cout<<v<<'\t'<<n<<'\t'<<k<<'\t'<<bg<<'\t'<<path<<'\t';for(int i=0;i<v;++i)cout<<(i?",":"")<<best[i];cout<<'\t'<<tested<<'\t'<<nodes<<'\t'<<timed<<'\t'<<proven<<'\n'<<flush;
 }return 0;}
