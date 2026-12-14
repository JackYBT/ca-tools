// Exact or bounded completion of one entire graph-CPHF column.
// Each component rejects an affine hyperplane of points per (t-1)-set.
// Enumerate shared coordinates and private points; the last component is a
// bitset intersection over all feasible private points. No global tabu walk.
#define main graph_solver_main
#include "graph_overlap_blocks.cpp"
#undef main
#include <limits>

struct ColumnSearch {
    const Problem& p;
    State z;
    int column, Pfull=1, words=0, last=-1, lastP=1, lastWords=0;
    int cap;
    double seconds;
    Rng rng;
    std::chrono::steady_clock::time_point start;
    std::vector<TSet> subsets;
    std::vector<int> shared, order;
    std::vector<std::vector<int>> priv;
    std::vector<std::vector<uint64_t>> bad;
    std::vector<std::vector<int>> fullcodes;
    std::vector<int> selected, blocked;
    std::vector<std::vector<uint64_t>> levels;
    std::unordered_map<int,std::vector<uint64_t>> lastCache;
    size_t nodes=0, leaves=0, assignments=0;
    bool expired=false, capped=false;
    ColumnSearch(const Problem&problem,const State&initial,int c,double budget,uint64_t seed,int domainCap,const std::vector<int>&exclude={}):p(problem),z(initial),column(c),cap(domainCap),seconds(budget),rng(seed),start(std::chrono::steady_clock::now()),priv(p.n),bad(p.n),fullcodes(p.n),selected(p.n,0),blocked(exclude) {
        for(int j=0;j<p.dim;j++)Pfull*=p.q;
        for(int v=0;v<p.V;v++)if(p.touches[v].size()==2)shared.push_back(v);
        for(int r=0;r<p.n;r++)for(int v:p.vars[r])if(p.touches[v].size()==1)priv[r].push_back(v);
        last=0;for(int r=1;r<p.n;r++)if(priv[r].size()>priv[last].size())last=r;
        for(int r=0;r<p.n;r++)if(r!=last)order.push_back(r);
        std::sort(order.begin(),order.end(),[&](int a,int b){return priv[a].size()<priv[b].size();});
        for(int j=0;j<int(priv[last].size());j++)lastP*=p.q;
        lastWords=(lastP+63)/64;
        TSet cur{};cur[p.t-1]=uint16_t(column);
        std::function<void(int,int)> rec=[&](int from,int dep){
            if(dep==p.t-1){subsets.push_back(cur);return;}
            for(int c=from;c<p.k;c++)if(c!=column){cur[dep]=uint16_t(c);rec(c+1,dep+1);}
        };rec(0,0);
        words=(int(subsets.size())+63)/64;
        levels.assign(p.n,std::vector<uint64_t>(words));
        std::fill(levels[0].begin(),levels[0].end(),~uint64_t(0));
        if(subsets.size()%64)levels[0].back()=(uint64_t(1)<<(subsets.size()%64))-1;
    }
    double elapsed()const{return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
    bool stopped(){if(elapsed()>=seconds)expired=true;return expired;}
    bool preprocess(){
        std::vector<int> powers(p.dim,1);for(int j=1;j<p.dim;j++)powers[j]=powers[j-1]*p.q;
        std::vector<std::vector<int>> points(Pfull,std::vector<int>(p.dim));
        for(int code=0;code<Pfull;code++){int x=code;for(int j=0;j<p.dim;j++){points[code][j]=x%p.q;x/=p.q;}}
        for(int r=0;r<p.n;r++){
            bad[r].assign(size_t(Pfull)*words,0);
            for(int i=0;i<int(subsets.size());i++){
                if((i&1023)==0&&stopped())return false;
                Vector h{};bool normal=p.null_normal(z,r,subsets[i],column,h);
                int pivot=-1;if(normal)for(int j=0;j<p.dim;j++)if(h[j+1]){pivot=j;break;}
                if(!normal||pivot<0){
                    bool allBad=!normal||h[0]==0;
                    if(allBad)for(int code=0;code<Pfull;code++)bad[r][size_t(code)*words+i/64]|=uint64_t(1)<<(i%64);
                    continue;
                }
                int restP=Pfull/p.q;
                for(int code=0;code<restP;code++){
                    int x=code,full=0,value=h[0];
                    for(int j=0;j<p.dim;j++)if(j!=pivot){int a=x%p.q;x/=p.q;full+=a*powers[j];value=p.f.add[value][p.f.mul[h[j+1]][a]];}
                    int a=p.f.mul[p.f.sub[0][value]][p.f.inv[h[pivot+1]]];full+=a*powers[pivot];
                    bad[r][size_t(full)*words+i/64]|=uint64_t(1)<<(i%64);
                }
            }
        }
        std::printf("COLUMN_PRECOMPUTED c=%d sets=%zu full_domain=%d last=%d last_private_domain=%d sec=%.3f\n",column,subsets.size(),Pfull,last,lastP,elapsed());std::fflush(stdout);
        return true;
    }
    int local_code(int r)const{
        int code=0,scale=1;for(int v:p.vars[r])if(p.touches[v].size()==2){code+=scale*z[v][column];scale*=p.q;}return code;
    }
    void build_codes(){
        for(int r=0;r<p.n;r++){
            int P=1;for(size_t j=0;j<priv[r].size();j++)P*=p.q;
            fullcodes[r].assign(P,0);
            for(int code=0;code<P;code++){
                int x=code,full=0,scale=1;
                for(int v:p.vars[r]){int a;if(p.touches[v].size()==2)a=z[v][column];else {a=x%p.q;x/=p.q;}full+=a*scale;scale*=p.q;}
                fullcodes[r][code]=full;
            }
        }
    }
    const std::vector<uint64_t>& last_masks(){
        int key=local_code(last);auto it=lastCache.find(key);if(it!=lastCache.end())return it->second;
        auto&table=lastCache[key];table.assign(size_t(subsets.size())*lastWords,0);
        for(int x=0;x<lastP;x++){
            const uint64_t*bits=&bad[last][size_t(fullcodes[last][x])*words];
            for(int w=0;w<words;w++){
                uint64_t v=bits[w];while(v){int bit=__builtin_ctzll(v);int i=w*64+bit;if(i<int(subsets.size()))table[size_t(i)*lastWords+x/64]|=uint64_t(1)<<(x%64);v&=v-1;}
            }
        }
        return table;
    }
    bool final_component(int depth,const std::vector<uint64_t>&table){
        leaves++;std::vector<uint64_t> possible(lastWords,~uint64_t(0));if(lastP%64)possible.back()=(uint64_t(1)<<(lastP%64))-1;
        const auto&left=levels[depth];
        for(int w=0;w<words;w++){
            uint64_t bits=left[w];while(bits){int b=__builtin_ctzll(bits);int i=w*64+b;bool any=false;
                for(int j=0;j<lastWords;j++){possible[j]&=~table[size_t(i)*lastWords+j];any|=possible[j]!=0;}
                if(!any)return false;bits&=bits-1;
            }
        }
        if(!blocked.empty()){
            bool same=true;for(int v:shared)if(z[v][column]!=blocked[v])same=false;
            for(int r:order){int code=0,scale=1;for(int v:priv[r]){code+=scale*blocked[v];scale*=p.q;}if(selected[r]!=code)same=false;}
            if(same){int code=0,scale=1;for(int v:priv[last]){code+=scale*blocked[v];scale*=p.q;}possible[code/64]&=~(uint64_t(1)<<(code%64));}
        }
        for(int j=0;j<lastWords;j++)if(possible[j]){selected[last]=j*64+__builtin_ctzll(possible[j]);return true;}
        return false;
    }
    bool recurse(int depth,const std::vector<uint64_t>&table){
        if((++nodes&1023)==0&&stopped())return false;
        if(depth==int(order.size()))return final_component(depth,table);
        int r=order[depth],P=int(fullcodes[r].size());
        std::vector<std::pair<int,int>> choices;choices.reserve(P);
        for(int x=0;x<P;x++){
            const uint64_t*bits=&bad[r][size_t(fullcodes[r][x])*words];int count=0;
            for(int w=0;w<words;w++)count+=__builtin_popcountll(levels[depth][w]&bits[w]);
            choices.emplace_back(count,x);
        }
        // Random tie order, with low remaining misses first.
        for(int j=P-1;j>0;j--)std::swap(choices[j],choices[rng.pick(j+1)]);
        std::stable_sort(choices.begin(),choices.end(),[](auto a,auto b){return a.first<b.first;});
        int limit=(cap>0&&depth>0)?std::min(P,cap):P;if(limit<P)capped=true;
        for(int j=0;j<limit&&!expired;j++){
            int x=choices[j].second;selected[r]=x;const uint64_t*bits=&bad[r][size_t(fullcodes[r][x])*words];
            for(int w=0;w<words;w++)levels[depth+1][w]=levels[depth][w]&bits[w];
            if(recurse(depth+1,table))return true;
        }
        return false;
    }
    bool run(){
        if(!preprocess())return false;
        int all=1,old=0,scale=1;for(int v:shared){all*=p.q;old+=z[v][column]*scale;scale*=p.q;}
        std::vector<int> choices(all);std::iota(choices.begin(),choices.end(),0);
        for(int i=all-1;i>0;i--)std::swap(choices[i],choices[rng.pick(i+1)]);
        auto it=std::find(choices.begin(),choices.end(),old);if(it!=choices.end())std::swap(choices[0],*it);
        for(int code:choices){
            if(stopped())break;int x=code;for(int v:shared){z[v][column]=x%p.q;x/=p.q;}
            build_codes();const auto&table=last_masks();assignments++;
            if(recurse(0,table)){
                for(int r=0;r<p.n;r++){int point=selected[r];for(int v:priv[r]){z[v][column]=point%p.q;point/=p.q;}}
                std::printf("COLUMN_FOUND c=%d nodes=%zu leaves=%zu shared_assignments=%zu capped=%d sec=%.3f\n",column,nodes,leaves,assignments,capped,elapsed());return true;
            }
        }
        std::printf("COLUMN_MISS c=%d nodes=%zu leaves=%zu shared_assignments=%zu/%d capped=%d expired=%d sec=%.3f\n",column,nodes,leaves,assignments,all,capped,expired,elapsed());return false;
    }
};
int main(int argc,char**argv){
    if(argc<9){std::fprintf(stderr,"Usage: complete_column t q n k graph seconds output init_state [seed] [private_cap=32]\n");return 2;}
    try{
        int t=std::atoi(argv[1]),q=std::atoi(argv[2]),n=std::atoi(argv[3]),k=std::atoi(argv[4]);std::string graph=argv[5];double seconds=std::atof(argv[6]);std::string output=argv[7],input=argv[8];uint64_t seed=argc>9?std::strtoull(argv[9],nullptr,10):72131;int cap=argc>10?std::atoi(argv[10]):32;int force=argc>11?std::atoi(argv[11]):-1;bool stateOnly=argc>12?std::atoi(argv[12])!=0:false;
        std::ifstream header(input);std::string magic;int T,Q,R,oldk;header>>magic>>T>>Q>>R>>oldk;
        Problem p(t,q,n,k,graph);State z=load_state(p,input);Rng rng(seed);for(auto&row:z)for(int&v:row)if(v<0)v=rng.pick(q);
        std::vector<int> columns,blocked;bool first=true;int missing=0;
        if(force>=0){if(force>=k)throw std::runtime_error("Forced column outside matrix");for(int v=0;v<p.V;v++)blocked.push_back(z[v][force]);for(int v=0;v<p.V;v++)z[v][force]=rng.pick(q);}
        for(const auto&s:p.sets){bool good=false;for(int r=0;r<n&&!good;r++)good=p.covers(z,r,s);if(!good){missing++;std::vector<int> cs(s.begin(),s.begin()+t);if(first){columns=cs;first=false;}else{std::vector<int>both;for(int c:columns)if(std::find(cs.begin(),cs.end(),c)!=cs.end())both.push_back(c);columns=both;}}}
        if(force>=0){columns={force};missing=std::max(missing,1);}
        if(!missing){if(oldk>=k)throw std::runtime_error("Input already rank-valid; require a genuinely new extension or repair");save_state(p,z,output+".state",0);if(stateOnly){std::printf("SAVED_VALID_RANDOM_EXTENSION_STATE %s.state\n",output.c_str());return 0;}size_t N=develop(p,z,output);std::printf("SAVED_VALID_RANDOM_EXTENSION %s N=%zu\n",output.c_str(),N);return 0;}
        std::printf("COLUMN_INIT t=%d q=%d n=%d k=%d graph=%s missing=%d repair_columns=%zu\n",t,q,n,k,graph.c_str(),missing,columns.size());std::fflush(stdout);
        auto started=std::chrono::steady_clock::now();
        for(int c:columns){double remain=seconds-std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();if(remain<=0)break;ColumnSearch solver(p,z,c,remain,seed+c*103,cap,blocked);if(!solver.run())continue;
            z=solver.z;for(const auto&s:p.sets){bool good=false;for(int r=0;r<n&&!good;r++)good=p.covers(z,r,s);if(!good)throw std::runtime_error("Final exact rank check failed");}
            save_state(p,z,output+".state",0);if(stateOnly){std::printf("SAVED_VALID_STATE %s.state\n",output.c_str());return 0;}size_t N=develop(p,z,output);std::printf("SAVED_VALID %s N=%zu\n",output.c_str(),N);return 0;
        }
        return 1;
    }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 2;}
}
