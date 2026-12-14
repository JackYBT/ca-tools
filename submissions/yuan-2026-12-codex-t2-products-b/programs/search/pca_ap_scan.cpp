#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){if(argc<2)return 2;ifstream inputs(argv[1]);int v;string path;while(inputs>>v>>path){vector<int>best(v);for(int&x:best)inputs>>x;ifstream f(path);string line;vector<vector<int>>a;while(getline(f,line)){if(line.empty()||line[0]=='#')continue;vector<int>r;if(line.find_first_of(" \t")==string::npos){for(char c:line)if(c!='\r')r.push_back(c=='*'?0:c-'0');}else{istringstream ss(line);int x;while(ss>>x)r.push_back(x);}if(!r.empty())a.push_back(r);}int n=a.size(),k=a[0].size();int bg=0;for(int c=0;c<k;++c){unsigned used=0;for(int r:best)used|=1u<<a[r][c];bg+=__builtin_popcount(used)==v;}auto start=chrono::steady_clock::now();int stride=1,winstride=0,winfirst=0;
 if(bg<k)for(;stride<n;++stride){if(chrono::duration<double>(chrono::steady_clock::now()-start).count()>0.050)break;int gc=gcd(n,stride),L=n/gc;if(L<v)continue;vector<int>good(n,0);for(int first=0;first<gc;++first){vector<int>cyc(L);int r=first;for(int i=0;i<L;++i){cyc[i]=r;r=(r+stride)%n;}for(int c=0;c<k;++c){int cnt[32]={0},distinct=0;for(int i=0;i<v;++i)if(++cnt[a[cyc[i]][c]]==1)++distinct;for(int i=0;i<L;++i){good[cyc[i]]+=distinct==v;if(--cnt[a[cyc[i]][c]]==0)--distinct;if(++cnt[a[cyc[(i+v)%L]][c]]==1)++distinct;}}}
  int wr=max_element(good.begin(),good.end())-good.begin();if(good[wr]>bg){bg=good[wr];winstride=stride;winfirst=wr;best.clear();for(int i=0,r=wr;i<v;++i,r=(r+stride)%n)best.push_back(r);}if(bg==k)break;
 }
 cout<<v<<'\t'<<n<<'\t'<<k<<'\t'<<bg<<'\t'<<path<<'\t';for(int i=0;i<v;++i)cout<<(i?",":"")<<best[i];cout<<'\t'<<stride<<'\t'<<winstride<<'\t'<<winfirst<<'\n'<<flush;
 }return 0;}
