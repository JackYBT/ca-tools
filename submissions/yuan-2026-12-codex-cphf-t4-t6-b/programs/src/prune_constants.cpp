// Delete a globally constant row only after checking every affected t-tuple.
// Other tuples are unchanged. The complete output is still checked by an exact checker.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
int main(int argc,char**argv){
 if(argc<7){std::fprintf(stderr,"Usage: prune_constants t k v INPUT OUTPUT max_remove\n");return 2;}
 try{
  int t=std::atoi(argv[1]),k=std::atoi(argv[2]),v=std::atoi(argv[3]),limit=std::atoi(argv[6]);
  std::ifstream in(argv[4]);if(!in)throw std::runtime_error("Cannot read parent");
  std::vector<std::vector<int>>rows;std::string line;
  while(std::getline(in,line)){
   if(line.empty()||line[0]=='#')continue;std::istringstream ss(line);std::vector<int>row;int x;
   if(v<=10&&line.find_first_of(" \t")==std::string::npos){for(char c:line)if(c>='0'&&c<='9')row.push_back(c-'0');}
   else while(ss>>x)row.push_back(x);
   if(row.empty())continue;if(int(row.size())!=k)throw std::runtime_error("Parent row width mismatch");for(int a:row)if(a<0||a>=v)throw std::runtime_error("Parent symbol outside alphabet");rows.push_back(std::move(row));
  }
  if(rows.empty())throw std::runtime_error("Empty parent");int N=int(rows.size()),words=(N+63)/64;std::vector<bool>active(N,true);std::vector<int>removed;
  for(int candidate=0;candidate<N&&int(removed.size())<limit;candidate++){
   int symbol=rows[candidate][0];if(!active[candidate]||!std::all_of(rows[candidate].begin(),rows[candidate].end(),[&](int a){return a==symbol;}))continue;
   std::vector<std::vector<uint64_t>>masks(k,std::vector<uint64_t>(words));
   for(int r=0;r<N;r++)if(active[r]&&r!=candidate)for(int c=0;c<k;c++)if(rows[r][c]==symbol)masks[c][r/64]|=uint64_t(1)<<(r%64);
   std::vector<std::vector<uint64_t>>level(t,std::vector<uint64_t>(words));bool good=true;
   std::function<void(int,int)>rec=[&](int start,int depth){
    for(int c=start;c<=k-(t-depth)&&good;c++){
     if(depth==t-1){bool any=false;for(int w=0;w<words;w++){uint64_t z=depth==0?masks[c][w]:(level[depth-1][w]&masks[c][w]);if(z){any=true;break;}}if(!any){good=false;return;}}
     else {bool any=false;for(int w=0;w<words;w++){uint64_t z=depth==0?masks[c][w]:(level[depth-1][w]&masks[c][w]);level[depth][w]=z;any|=z!=0;}if(!any){good=false;return;}rec(c+1,depth+1);}
    }
   };rec(0,0);
   if(good){active[candidate]=false;removed.push_back(candidate);std::printf("REMOVED row=%d symbol=%d\n",candidate,symbol);}
  }
  if(removed.empty()){std::printf("NO_REDUNDANT_CONSTANT N=%d\n",N);return 1;}
  std::ofstream out(argv[5]);if(!out)throw std::runtime_error("Cannot write reduced candidate");out<<"# Constant-row deletion; every affected constant t-tuple was checked exactly\n";
  for(int r=0;r<N;r++)if(active[r]){for(int c=0;c<k;c++){if(c)out<<' ';out<<rows[r][c];}out<<'\n';}
  out.close();if(!out)throw std::runtime_error("Output write failed");std::printf("SAVED_REQUIRES_CHECK N=%d removed=%zu\n",N-int(removed.size()),removed.size());return 0;
 }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 2;}
}
