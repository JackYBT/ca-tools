#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char**argv){if(argc<2)return 2;ifstream inputs(argv[1]);int v;string path;while(inputs>>v>>path){ifstream f(path);string line;vector<vector<int>> A;while(getline(f,line)){auto b=line.find_first_not_of(" \t\r");if(b==string::npos||line[b]=='#')continue;auto e=line.find_last_not_of(" \t\r");line=line.substr(b,e-b+1);vector<int>r;if(line.find_first_of(" \t")==string::npos){for(char c:line)r.push_back(c=='*'?0:c-'0');}else{istringstream s(line);int x;while(s>>x)r.push_back(x);}if(!r.empty())A.push_back(r);}if(A.empty())return 3;int n=A.size(),k=A[0].size();for(auto&r:A)if(r.size()!=k){cerr<<"Badwidth "<<path<<'\n';return 4;}vector<int>good(n-v+1);for(int j=0;j<k;j++){int counts[32]={0},d=0;for(int r=0;r<v;r++)if(++counts[A[r][j]]==1)d++;if(d==v)good[0]++;for(int s=1;s<=n-v;s++){if(--counts[A[s-1][j]]==0)d--;if(++counts[A[s+v-1][j]]==1)d++;if(d==v)good[s]++;}}auto best=max_element(good.begin(),good.end());cout<<v<<'\t'<<n<<'\t'<<k<<'\t'<<*best<<'\t'<<(best-good.begin())<<'\t'<<path<<'\n';}}
