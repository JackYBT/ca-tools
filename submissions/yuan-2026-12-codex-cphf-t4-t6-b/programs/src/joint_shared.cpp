// Joint completion of the shared projective head and every private tail.
// A rank constraint rejects one hyperplane per component. Enumerate the head,
// choose private tails, and intersect feasible values for the final component.
#define main graph_solver_main
#include "graph_overlap_blocks.cpp"
#undef main
#include <iomanip>

struct Common {
    int t,q,n,k,s,P=1,H,words;
    Field f;
    std::vector<Vector> heads,tail;
    std::vector<Vector> label;
    State M;
    std::vector<TSet> sets;
    Common(const std::string&path,int target,uint64_t seed):t(0),q(0),n(0),k(0),s(0),f(read_q(path)){
        std::ifstream in(path);int old;in>>t>>q>>n>>old>>s;
        if(!in||t<4||t>6||s<1||s>=t)throw std::runtime_error("Bad shared family header");
        k=target>0?target:old;
        for(int j=0;j<t-s;j++)P*=q;
        tail.resize(P);for(int code=0;code<P;code++){int x=code;for(int j=0;j<t-s;j++){tail[code][j]=x%q;x/=q;}}
        int Q=1;for(int j=0;j<s;j++)Q*=q;
        for(int code=1;code<Q;code++){
            Vector a{};int x=code;for(int j=0;j<s;j++){a[j]=x%q;x/=q;}int first=0;while(a[first]==0)first++;if(a[first]==1)heads.push_back(a);
        }
        heads.push_back(Vector{});H=int(heads.size());
        label.resize(k);M.assign(n,std::vector<int>(k));Rng rng(seed);
        for(int c=0;c<old;c++)for(int j=0;j<s;j++){int a;in>>a;if(c<k)label[c][j]=a;}
        for(int r=0;r<n;r++)for(int c=0;c<old;c++){int a;in>>a;if(c<k)M[r][c]=a;}
        if(!in)throw std::runtime_error("Truncated shared state");
        for(int c=old;c<k;c++){label[c]=heads[rng.pick(H)];for(int r=0;r<n;r++)M[r][c]=rng.pick(P);}
        for(int c=0;c<k;c++){
            int first=0;while(first<s&&label[c][first]==0)first++;
            if(first<s){int iv=f.inv[label[c][first]];for(int j=0;j<s;j++)label[c][j]=f.mul[label[c][j]][iv];for(int r=0;r<n;r++){int code=0,pw=1;for(int j=0;j<t-s;j++){code+=pw*f.mul[tail[M[r][c]][j]][iv];pw*=q;}M[r][c]=code;}}
        }
        generate();
    }
    static int read_q(const std::string&path){std::ifstream in(path);int T,Q;in>>T>>Q;if(!in)throw std::runtime_error("Cannot read shared state");return Q;}
    void generate(){sets.clear();TSet a{};std::function<void(int,int)> rec=[&](int from,int dep){if(dep==t){sets.push_back(a);return;}for(int c=from;c<=k-(t-dep);c++){a[dep]=uint16_t(c);rec(c+1,dep+1);}};rec(0,0);}
    Vector point(int r,int c)const{Vector a=label[c];for(int j=0;j<t-s;j++)a[s+j]=tail[M[r][c]][j];return a;}
    bool normal(int r,const TSet&set,int excluded,Vector&h)const{
        int a[6][6]{},piv[6]{},rows=0;
        for(int j=0;j<t;j++)if(int(set[j])!=excluded){Vector v=point(r,set[j]);for(int d=0;d<t;d++)a[rows][d]=v[d];rows++;}
        int rank=0;
        for(int c=0;c<t&&rank<rows;c++){int i=rank;while(i<rows&&a[i][c]==0)i++;if(i==rows)continue;for(int j=c;j<t;j++)std::swap(a[i][j],a[rank][j]);int iv=f.inv[a[rank][c]];for(int j=c;j<t;j++)a[rank][j]=f.mul[a[rank][j]][iv];for(int u=0;u<rows;u++)if(u!=rank&&a[u][c]){int z=a[u][c];for(int j=c;j<t;j++)a[u][j]=f.sub[a[u][j]][f.mul[z][a[rank][j]]];}piv[rank++]=c;}
        if(rank!=rows)return false;bool pivot[6]{};for(int i=0;i<rank;i++)pivot[piv[i]]=true;int free=0;while(pivot[free])free++;h.fill(0);h[free]=1;for(int i=0;i<rank;i++)h[piv[i]]=f.sub[0][a[i][free]];return true;
    }
    bool covers(int r,const TSet&set)const{Vector h;if(!normal(r,set,set[0],h))return false;Vector v=point(r,set[0]);int dot=0;for(int j=0;j<t;j++)dot=f.add[dot][f.mul[v[j]][h[j]]];return dot!=0;}
    std::vector<TSet> missing()const{std::vector<TSet> miss;for(const auto&set:sets){bool good=false;for(int r=0;r<n&&!good;r++)good=covers(r,set);if(!good)miss.push_back(set);}return miss;}
    void restrict_to(const std::vector<int>&keep){auto oldLabel=label;State oldM=M;k=int(keep.size());label.resize(k);M.assign(n,std::vector<int>(k));for(int c=0;c<k;c++){label[c]=oldLabel[keep[c]];for(int r=0;r<n;r++)M[r][c]=oldM[r][keep[c]];}generate();}
    void save(const std::string&path)const{std::ofstream out(path);if(!out)throw std::runtime_error("Cannot save state");out<<t<<' '<<q<<' '<<n<<' '<<k<<' '<<s<<'\n';for(const auto&a:label){for(int j=0;j<s;j++)out<<a[j]<<' ';out<<'\n';}for(const auto&row:M){for(int a:row)out<<a<<' ';out<<'\n';}}
    size_t develop(const std::string&path)const{
        int Q=1;for(int j=0;j<t;j++)Q*=q;
        std::unordered_set<std::string> seen;std::vector<std::string> rows;seen.reserve(size_t(n)*Q);
        for(int r=0;r<n;r++)for(int code=0;code<Q;code++){Vector x{};int value=code;for(int j=0;j<t;j++){x[j]=value%q;value/=q;}std::string row(k,'\0');for(int c=0;c<k;c++){Vector a=point(r,c);int z=0;for(int j=0;j<t;j++)z=f.add[z][f.mul[x[j]][a[j]]];row[c]=char(z);}if(seen.insert(row).second)rows.push_back(std::move(row));}
        std::ofstream out(path);out<<"# joint projective-head/private-tail completion; explicit deduplicated linear-code union\n";for(const auto&row:rows){for(int c=0;c<k;c++){if(c)out<<' ';out<<int(static_cast<unsigned char>(row[c]));}out<<'\n';}return rows.size();
    }
};
struct Joint {
    Common& p;int c,cap,words;double budget;Rng rng;
    std::chrono::steady_clock::time_point begin;
    std::vector<TSet> sets;
    std::vector<std::vector<uint64_t>> bad,levels;
    std::vector<int> selected,blocked;
    int blockedHead=-1,head=0;
    size_t nodes=0,leaves=0;bool expired=false,capped=false;
    Joint(Common&problem,int column,double seconds,int limit,uint64_t seed,bool exclude):p(problem),c(column),cap(limit),budget(seconds),rng(seed),begin(std::chrono::steady_clock::now()),bad(p.n),selected(p.n){
        TSet a{};a[p.t-1]=uint16_t(c);std::function<void(int,int)> rec=[&](int from,int dep){if(dep==p.t-1){sets.push_back(a);return;}for(int j=from;j<p.k;j++)if(j!=c){a[dep]=uint16_t(j);rec(j+1,dep+1);}};rec(0,0);words=(int(sets.size())+63)/64;levels.assign(p.n,std::vector<uint64_t>(words));std::fill(levels[0].begin(),levels[0].end(),~uint64_t(0));if(sets.size()%64)levels[0].back()=(uint64_t(1)<<(sets.size()%64))-1;
        if(exclude){for(int h=0;h<p.H;h++)if(p.heads[h]==p.label[c])blockedHead=h;for(int r=0;r<p.n;r++)blocked.push_back(p.M[r][c]);}
    }
    double elapsed()const{return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();}
    bool stop(){if(elapsed()>budget)expired=true;return expired;}
    bool precompute(){
        int dim=p.t-p.s,pivotPower=1;
        for(int r=0;r<p.n;r++){
            bad[r].assign(size_t(p.H)*p.P*words,0);
            for(int i=0;i<int(sets.size());i++){
                if((i&1023)==0&&stop())return false;Vector h{};bool normal=p.normal(r,sets[i],c,h);int pivot=-1;if(normal)for(int d=0;d<dim;d++)if(h[p.s+d]){pivot=d;break;}
                for(int hi=0;hi<p.H;hi++){
                    int rhs=0;if(normal)for(int j=0;j<p.s;j++)rhs=p.f.add[rhs][p.f.mul[h[j]][p.heads[hi][j]]];
                    if(!normal||pivot<0){if(!normal||rhs==0)for(int x=0;x<p.P;x++)bad[r][(size_t(hi)*p.P+x)*words+i/64]|=uint64_t(1)<<(i%64);continue;}
                    for(int code=0;code<p.P/p.q;code++){
                        int x=code,full=0,pw=1,dot=rhs,pivpw=1;for(int d=0;d<dim;d++){if(d==pivot)pivpw=pw;else{int z=x%p.q;x/=p.q;dot=p.f.add[dot][p.f.mul[h[p.s+d]][z]];full+=pw*z;}pw*=p.q;}
                        int z=p.f.mul[p.f.sub[0][dot]][p.f.inv[h[p.s+pivot]]];full+=pivpw*z;
                        bad[r][(size_t(hi)*p.P+full)*words+i/64]|=uint64_t(1)<<(i%64);
                    }
                }
            }
        }
        return true;
    }
    bool final(int depth,const std::vector<uint64_t>&table){
        leaves++;int pw=(p.P+63)/64;std::vector<uint64_t> allowed(pw,~uint64_t(0));if(p.P%64)allowed.back()=(uint64_t(1)<<(p.P%64))-1;
        for(int w=0;w<words;w++){uint64_t bits=levels[depth][w];while(bits){int b=__builtin_ctzll(bits),i=w*64+b;bool any=false;for(int j=0;j<pw;j++){allowed[j]&=~table[size_t(i)*pw+j];any|=allowed[j]!=0;}if(!any)return false;bits&=bits-1;}}
        if(head==blockedHead){bool same=true;for(int r=0;r<p.n-1;r++)same&=selected[r]==blocked[r];if(same)allowed[blocked.back()/64]&=~(uint64_t(1)<<(blocked.back()%64));}
        for(int j=0;j<pw;j++)if(allowed[j]){selected.back()=j*64+__builtin_ctzll(allowed[j]);return true;}return false;
    }
    bool recurse(int depth,const std::vector<uint64_t>&table){
        if((++nodes&1023)==0&&stop())return false;if(depth==p.n-1)return final(depth,table);
        std::vector<std::pair<int,int>> choices;choices.reserve(p.P);
        for(int x=0;x<p.P;x++){const uint64_t*b=&bad[depth][(size_t(head)*p.P+x)*words];int count=0;for(int w=0;w<words;w++)count+=__builtin_popcountll(levels[depth][w]&b[w]);choices.emplace_back(count,x);}
        for(int j=p.P-1;j>0;j--)std::swap(choices[j],choices[rng.pick(j+1)]);std::stable_sort(choices.begin(),choices.end(),[](auto a,auto b){return a.first<b.first;});int limit=cap>0&&depth>0?std::min(cap,p.P):p.P;capped|=limit<p.P;
        for(int j=0;j<limit&&!expired;j++){int x=choices[j].second;selected[depth]=x;const uint64_t*b=&bad[depth][(size_t(head)*p.P+x)*words];for(int w=0;w<words;w++)levels[depth+1][w]=levels[depth][w]&b[w];if(recurse(depth+1,table))return true;}return false;
    }
    bool run(){
        if(!precompute())return false;std::vector<int> hs(p.H);std::iota(hs.begin(),hs.end(),0);for(int j=p.H-1;j>0;j--)std::swap(hs[j],hs[rng.pick(j+1)]);
        int last=p.n-1,pw=(p.P+63)/64;
        for(int hi:hs){if(stop())break;head=hi;std::vector<uint64_t> table(size_t(sets.size())*pw,0);
            for(int x=0;x<p.P;x++){const uint64_t*b=&bad[last][(size_t(hi)*p.P+x)*words];for(int w=0;w<words;w++){uint64_t bits=b[w];while(bits){int bit=__builtin_ctzll(bits),i=w*64+bit;table[size_t(i)*pw+x/64]|=uint64_t(1)<<(x%64);bits&=bits-1;}}}
            if(recurse(0,table)){p.label[c]=p.heads[hi];for(int r=0;r<p.n;r++)p.M[r][c]=selected[r];std::printf("JOINT_FOUND c=%d H=%d P=%d nodes=%zu leaves=%zu capped=%d sec=%.3f\n",c,p.H,p.P,nodes,leaves,capped,elapsed());return true;}
        }
        std::printf("JOINT_MISS c=%d H=%d P=%d nodes=%zu leaves=%zu capped=%d expired=%d sec=%.3f\n",c,p.H,p.P,nodes,leaves,capped,expired,elapsed());return false;
    }
};
int main(int argc,char**argv){
    if(argc<6){std::fprintf(stderr,"Usage: joint_shared INPUT target_k seconds OUTPUT seed [cap=48] [force=-1] [state_only=0]; target_k=0 trims rank misses\n");return 2;}
    try{
        std::string input=argv[1],output=argv[4];int target=std::atoi(argv[2]);double seconds=std::atof(argv[3]);uint64_t seed=std::strtoull(argv[5],nullptr,10);int cap=argc>6?std::atoi(argv[6]):48,force=argc>7?std::atoi(argv[7]):-1;bool stateOnly=argc>8?std::atoi(argv[8])!=0:false;
        Common p(input,target,seed);auto miss=p.missing();
        if(target==0){std::vector<bool>alive(p.k,true);while(!miss.empty()){std::vector<int>degree(p.k);for(const auto&s:miss)for(int j=0;j<p.t;j++)degree[s[j]]++;int c=int(std::max_element(degree.begin(),degree.end())-degree.begin());alive[c]=false;miss.erase(std::remove_if(miss.begin(),miss.end(),[&](const auto&s){return std::find(s.begin(),s.begin()+p.t,c)!=s.begin()+p.t;}),miss.end());}std::vector<int>keep;for(int c=0;c<p.k;c++)if(alive[c])keep.push_back(c);p.restrict_to(keep);p.save(output+".state");std::printf("TRIMMED t=%d q=%d n=%d shared=%d k=%d\n",p.t,p.q,p.n,p.s,p.k);return 0;}
        std::vector<int> columns;
        if(force>=0){if(force>=p.k)throw std::runtime_error("Forced column outside matrix");columns={force};}
        else if(miss.empty()){p.save(output+".state");if(!stateOnly){size_t N=p.develop(output);std::printf("SAVED_VALID N=%zu k=%d\n",N,p.k);}return 0;}
        else {for(int j=0;j<p.t;j++)columns.push_back(miss[0][j]);for(const auto&s:miss)columns.erase(std::remove_if(columns.begin(),columns.end(),[&](int c){return std::find(s.begin(),s.begin()+p.t,c)==s.begin()+p.t;}),columns.end());}
        auto begin=std::chrono::steady_clock::now();for(int c:columns){double remain=seconds-std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();if(remain<=0)break;Joint solver(p,c,remain,cap,seed+c*131,force>=0);if(!solver.run())continue;if(!p.missing().empty())throw std::runtime_error("Final exhaustive rank check failed");p.save(output+".state");if(!stateOnly){size_t N=p.develop(output);std::printf("SAVED_VALID N=%zu k=%d\n",N,p.k);}return 0;}return 1;
    }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 2;}
}
