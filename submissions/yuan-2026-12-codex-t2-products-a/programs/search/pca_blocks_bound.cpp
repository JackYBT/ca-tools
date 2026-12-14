#include <algorithm>
#include <chrono>
#include <cstdint>
#include <functional>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char**argv){if(argc<2)return 2;ifstream input(argv[1]);int v;string path;mt19937 rng(32761212);
 while(input>>v>>path){vector<int>init(v);for(int&x:init)input>>x;ifstream f(path);string line;vector<vector<int>>a;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;vector<int>r;if(line.find_first_of(" \t")==string::npos){for(char c:line)if(c!='\r')r.push_back(c=='*'?0:c-'0');}else{istringstream ss(line);int x;while(ss>>x)r.push_back(x);}if(!r.empty())a.push_back(r);}int n=a.size(),k=a[0].size(),nw=(k+63)/64;vector<int>best=init;int bestgood=0;for(int j=0;j<k;++j){uint32_t used=0;for(int r:init)used|=1u<<a[r][j];bestgood+=__builtin_popcount(used)==v;}
  uint64_t nodes=0;bool timed=false;
  if(bestgood<k&&!(n==v*v&&k==v+1&&bestgood==v)&&n<=700&&(v<=5||bestgood*100>=45*k)){
   vector<int>order=init;vector<int>rest;for(int r=0;r<n;++r)if(find(init.begin(),init.end(),r)==init.end())rest.push_back(r);shuffle(rest.begin(),rest.end(),rng);order.insert(order.end(),rest.begin(),rest.end());vector<uint64_t>dm(size_t(n)*n*nw,0);
   for(int i=0;i<n;++i)for(int j=0;j<i;++j){auto*p=&dm[(size_t(i)*n+j)*nw];for(int c=0;c<k;++c)if(a[order[i]][c]!=a[order[j]][c])p[c/64]|=uint64_t(1)<<(c%64);copy(p,p+nw,&dm[(size_t(j)*n+i)*nw]);}
   vector<int>chosen;vector<uint64_t>all(nw,~uint64_t(0));if(k%64)all.back()=(uint64_t(1)<<(k%64))-1;auto start=chrono::steady_clock::now();
   function<void(int,const vector<uint64_t>&)>dfs=[&](int first,const vector<uint64_t>&mask){
    if(timed)return;if((++nodes&1023)==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.10){timed=true;return;}int left=v-chosen.size();
    for(int r=first;r<=n-left;++r){vector<uint64_t>nm=mask;for(int old:chosen){const uint64_t*p=&dm[(size_t(r)*n+old)*nw];for(int w=0;w<nw;++w)nm[w]&=p[w];}int sc=0;for(uint64_t x:nm)sc+=__builtin_popcountll(x);if(sc<=bestgood)continue;chosen.push_back(r);if(chosen.size()==size_t(v)){bestgood=sc;best.clear();for(int x:chosen)best.push_back(order[x]);}else dfs(r+1,nm);chosen.pop_back();if(timed||bestgood==k)return;}
   };dfs(0,all);
  }
  cout<<v<<'\t'<<n<<'\t'<<k<<'\t'<<bestgood<<'\t'<<path<<'\t';for(int i=0;i<v;++i)cout<<(i?",":"")<<best[i];cout<<'\t'<<nodes<<'\t'<<timed<<'\n'<<flush;
 }
 return 0;}
