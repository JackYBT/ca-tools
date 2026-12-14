// Affine CPHFs with coordinate functions shared along edges of a graph.
// Independent Codex implementation, 2026-12-12. No array input is required.
// CLI: graph_overlap t q n k graph seconds threads output_file [seed] [init_state]
// graph: cycle | path | star | clique | matching | none; degree <= t-1.
// Each component has coefficient vector (1, incident_edge_values, private_values).
// Scalar moves affect at most two components. The explicit OA union is deduped.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <numeric>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <unordered_map>
#include <utility>
#include <vector>

struct Field {
    int q,add[32][32]{},sub[32][32]{},mul[32][32]{},inv[32]{};
    explicit Field(int order):q(order){
        if(q!=2&&q!=3&&q!=4&&q!=5&&q!=7&&q!=8&&q!=9&&q!=11&&q!=13&&q!=16&&q!=17&&q!=19&&q!=23&&q!=25)throw std::runtime_error("Unsupported field order");
        int p=q,d=1,poly=0;if(q==4){p=2;d=2;poly=7;}if(q==8){p=2;d=3;poly=11;}if(q==9){p=3;d=2;poly=10;}if(q==16){p=2;d=4;poly=19;}if(q==25){p=5;d=2;poly=27;}
        for(int a=0;a<q;a++)for(int b=0;b<q;b++){
            if(d==1){add[a][b]=(a+b)%p;sub[a][b]=(a-b+p)%p;mul[a][b]=a*b%p;continue;}
            int av[4]{},bv[4]{},cv[8]{},pv[5]{},x=a,y=b,z=poly;
            for(int i=0;i<d;i++){av[i]=x%p;x/=p;bv[i]=y%p;y/=p;}for(int i=0;i<=d;i++){pv[i]=z%p;z/=p;}
            int va=0,vs=0,scale=1;for(int i=0;i<d;i++){va+=scale*((av[i]+bv[i])%p);vs+=scale*((av[i]-bv[i]+p)%p);scale*=p;}add[a][b]=va;sub[a][b]=vs;
            for(int i=0;i<d;i++)for(int j=0;j<d;j++)cv[i+j]=(cv[i+j]+av[i]*bv[j])%p;
            for(int i=2*d-2;i>=d;i--){int factor=cv[i];for(int j=0;j<=d;j++)cv[i-d+j]=(cv[i-d+j]-factor*pv[j]%p+p)%p;}
            int vm=0;scale=1;for(int i=0;i<d;i++){vm+=scale*cv[i];scale*=p;}mul[a][b]=vm;
        }
        for(int a=1;a<q;a++){for(int b=1;b<q;b++)if(mul[a][b]==1)inv[a]=b;assert(inv[a]);}
    }
};
using Vector=std::array<int,6>;
using TSet=std::array<uint16_t,6>;
using State=std::vector<std::vector<int>>;
struct Rng {
    uint64_t s;explicit Rng(uint64_t seed):s(seed?seed:1){}
    uint64_t next(){s^=s>>12;s^=s<<25;s^=s>>27;return s*2685821657736338717ULL;}
    int pick(int n){assert(n>0);return int(next()%uint64_t(n));}
};
struct Touch {int component,coordinate;};

struct Problem {
    int t,q,n,k,dim,V=0;
    std::string graph;
    Field f;
    std::vector<std::pair<int,int>> edges;
    std::vector<std::vector<int>> vars;
    std::vector<std::vector<Touch>> touches;
    std::vector<TSet> sets;
    std::vector<std::vector<int>> incident;
    Problem(int strength,int order,int components,int columns,const std::string&kind):t(strength),q(order),n(components),k(columns),dim(t-1),graph(kind),f(q),vars(n),incident(k){
        if(t<4||t>6||n<1||k<t||k>65535)throw std::runtime_error("Bad t/n/k");
        auto edge=[&](int a,int b){if(a>b)std::swap(a,b);if(a!=b && std::find(edges.begin(),edges.end(),std::make_pair(a,b))==edges.end())edges.emplace_back(a,b);};
        if(graph=="path"||graph=="cycle"){for(int r=1;r<n;r++)edge(r-1,r);if(graph=="cycle"&&n>2)edge(n-1,0);}
        else if(graph=="star"){for(int r=1;r<n;r++)edge(0,r);}
        else if(graph=="clique"){for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)edge(a,b);}
        else if(graph=="matching"){for(int a=0;a+1<n;a+=2)edge(a,a+1);}
        else if(graph!="none")throw std::runtime_error("Unknown graph");
        for(auto [a,b]:edges){int id=V++;vars[a].push_back(id);vars[b].push_back(id);}
        for(int r=0;r<n;r++){
            if(int(vars[r].size())>dim)throw std::runtime_error("Graph degree exceeds t-1");
            while(int(vars[r].size())<dim)vars[r].push_back(V++);
        }
        touches.resize(V);for(int r=0;r<n;r++)for(int j=0;j<dim;j++)touches[vars[r][j]].push_back({r,j+1});
        for(const auto&v:touches)assert(v.size()>=1&&v.size()<=2);
        TSet s{};std::function<void(int,int)> rec=[&](int start,int depth){
            if(depth==t){int id=int(sets.size());sets.push_back(s);for(int j=0;j<t;j++)incident[s[j]].push_back(id);return;}
            for(int c=start;c<=k-(t-depth);c++){s[depth]=uint16_t(c);rec(c+1,depth+1);}
        };rec(0,0);
    }
    Vector point(const State&z,int r,int c)const {Vector a{};a[0]=1;for(int j=0;j<dim;j++)a[j+1]=z[vars[r][j]][c];return a;}
    bool null_normal(const State&z,int r,const TSet&s,int excluded,Vector&h)const {
        int a[6][6]{},piv[6]{},rows=0;
        for(int j=0;j<t;j++)if(s[j]!=excluded){Vector v=point(z,r,s[j]);for(int d=0;d<t;d++)a[rows][d]=v[d];rows++;}
        int rank=0;
        for(int c=0;c<t&&rank<rows;c++){
            int i=rank;while(i<rows&&a[i][c]==0)i++;if(i==rows)continue;
            if(i!=rank)for(int j=c;j<t;j++)std::swap(a[i][j],a[rank][j]);
            int iv=f.inv[a[rank][c]];for(int j=c;j<t;j++)a[rank][j]=f.mul[a[rank][j]][iv];
            for(int u=0;u<rows;u++)if(u!=rank&&a[u][c]){int scale=a[u][c];for(int j=c;j<t;j++)a[u][j]=f.sub[a[u][j]][f.mul[scale][a[rank][j]]];}
            piv[rank++]=c;
        }
        if(rank<rows)return false;
        bool isp[6]{};for(int i=0;i<rank;i++)isp[piv[i]]=true;int free=0;while(isp[free])free++;
        h.fill(0);h[free]=1;for(int i=0;i<rank;i++)h[piv[i]]=f.sub[0][a[i][free]];return true;
    }
    bool covers(const State&z,int r,const TSet&s)const {
        Vector h;if(!null_normal(z,r,s,s[0],h))return false;Vector v=point(z,r,s[0]);int dot=0;
        for(int j=0;j<t;j++)dot=f.add[dot][f.mul[h[j]][v[j]]];return dot!=0;
    }
    // Joint failure in all affected components is: every v (-1), no v (-2),
    // or one field value. Unaffected coverage is screened by the caller.
    int forbidden_value(const State&z,int var,int c,const TSet&s)const {
        int root=-1;
        for(const Touch&touch:touches[var]){
            Vector h;if(!null_normal(z,touch.component,s,c,h))continue; // Always singular.
            Vector v=point(z,touch.component,c);int b=0;
            for(int j=0;j<t;j++)if(j!=touch.coordinate)b=f.add[b][f.mul[h[j]][v[j]]];
            int a=h[touch.coordinate];
            if(a==0){if(b!=0)return -2;continue;}
            int value=f.mul[f.sub[0][b]][f.inv[a]];
            if(root>=0&&root!=value)return -2;root=value;
        }return root;
    }
};

static void save_state(const Problem&p,const State&z,const std::string&path,int misses){
    std::ofstream out(path);if(!out)throw std::runtime_error("Cannot write state "+path);
    out<<"GRAPH_OVERLAP_V1 "<<p.t<<' '<<p.q<<' '<<p.n<<' '<<p.k<<' '<<p.V<<' '<<p.edges.size()<<' '<<p.graph<<' '<<misses<<'\n';
    for(const auto&row:p.vars){for(int x:row)out<<x<<' ';out<<'\n';}
    for(const auto&row:z){for(int x:row)out<<x<<' ';out<<'\n';}
}
static State load_state(const Problem&p,const std::string&path){
    if(path.empty())return {};std::ifstream in(path);if(!in)throw std::runtime_error("Cannot read initial state "+path);
    std::string magic,kind;int t,q,n,k,V,E,miss;if(!(in>>magic>>t>>q>>n>>k>>V>>E>>kind>>miss))throw std::runtime_error("Truncated state header");
    if(magic!="GRAPH_OVERLAP_V1"||t!=p.t||q!=p.q||n!=p.n||V!=p.V||kind!=p.graph)throw std::runtime_error("Initial state shape/graph mismatch");
    for(const auto&row:p.vars)for(int expected:row){int actual;if(!(in>>actual))throw std::runtime_error("Truncated variable map");if(actual!=expected)throw std::runtime_error("Initial variable map mismatch");}
    State z(V,std::vector<int>(p.k,-1));
    for(int v=0;v<V;v++)for(int c=0;c<k;c++){int value;if(!(in>>value))throw std::runtime_error("Truncated initial state");if(value<0||value>=q)throw std::runtime_error("Initial state symbol out of range");if(c<p.k)z[v][c]=value;}
    if(!in)throw std::runtime_error("Truncated initial state");return z;
}

struct Result {State state;int misses=-1;};
struct Bundle {
    std::vector<int> variables,coordinates,components;
    std::vector<std::vector<int>> values;
    std::unordered_map<int,std::vector<int>> hyperplanes;
    size_t tabu_offset=0;
    explicit Bundle(const Problem&p,const std::vector<int>&vars):variables(vars){
        assert(!variables.empty());int dimension=int(variables.size()),P=1;for(int j=0;j<dimension;j++)P*=p.q;
        values.assign(P,std::vector<int>(dimension));
        for(int code=0;code<P;code++){int x=code;for(int j=0;j<dimension;j++){values[code][j]=x%p.q;x/=p.q;}}
        if(dimension==1){for(const auto&touch:p.touches[variables[0]])components.push_back(touch.component);return;}
        int component=p.touches[variables[0]][0].component;components.push_back(component);
        for(int var:variables){assert(p.touches[var].size()==1&&p.touches[var][0].component==component);coordinates.push_back(p.touches[var][0].coordinate);}
        if(P>4096)throw std::runtime_error("Private bundle domain exceeds4096; use a smaller q or scalar solver");
        // All affine hyperplanes of the private-vector domain. Each canonical
        // normal contributes P entries across its q disjoint level sets.
        for(int code=1;code<P;code++){
            int first=0;while(values[code][first]==0)first++;if(values[code][first]!=1)continue;
            for(int rhs=0;rhs<p.q;rhs++)hyperplanes[code*p.q+rhs]={};
            for(int candidate=0;candidate<P;candidate++){
                int dot=0;for(int j=0;j<dimension;j++)dot=p.f.add[dot][p.f.mul[values[code][j]][values[candidate][j]]];
                hyperplanes[code*p.q+dot].push_back(candidate);
            }
        }
    }
    int current(const Problem&p,const State&z,int c)const {int code=0,scale=1;for(int var:variables){code+=scale*z[var][c];scale*=p.q;}return code;}
    void assign(State&z,int c,int value)const {for(size_t j=0;j<variables.size();j++)z[variables[j]][c]=values[value][j];}
    const std::vector<int>* forbidden(const Problem&p,const State&z,int c,const TSet&s)const {
        assert(variables.size()>1);int r=components[0];Vector h;if(!p.null_normal(z,r,s,c,h))return nullptr;
        bool varied[6]{};for(int coordinate:coordinates)varied[coordinate]=true;
        Vector point=p.point(z,r,c);int rhs=0;
        for(int j=0;j<p.t;j++)if(!varied[j])rhs=p.f.add[rhs][p.f.mul[h[j]][point[j]]];rhs=p.f.sub[0][rhs];
        int first=0;while(first<int(coordinates.size())&&h[coordinates[first]]==0)first++;
        if(first==int(coordinates.size()))return nullptr; // All or none; delta zero.
        int iv=p.f.inv[h[coordinates[first]]],code=0,scale=1;
        for(int coordinate:coordinates){code+=scale*p.f.mul[h[coordinate]][iv];scale*=p.q;}
        return &hyperplanes.at(code*p.q+p.f.mul[rhs][iv]);
    }
};
static std::vector<Bundle> make_bundles(const Problem&p){
    std::vector<Bundle> bundles;
    for(int var=0;var<p.V;var++)if(p.touches[var].size()==2)bundles.emplace_back(p,std::vector<int>{var});
    for(int r=0;r<p.n;r++){
        std::vector<int> private_vars;for(int var:p.vars[r])if(p.touches[var].size()==1)private_vars.push_back(var);
        if(!private_vars.empty())bundles.emplace_back(p,private_vars);
    }
    size_t offset=0;for(auto&bundle:bundles){bundle.tabu_offset=offset;offset+=size_t(p.k)*bundle.values.size();}
    std::printf("BUNDLES count=%zu domains=",bundles.size());for(const auto&bundle:bundles)std::printf("%zu,",bundle.values.size());std::printf("\n");std::fflush(stdout);
    return bundles;
}
static Result solve(const Problem&p,double seconds,int threads,uint64_t seed,const State&initial){
    auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    int S=int(p.sets.size());std::atomic<int> global_best(S+1);std::atomic<bool> found(false);Result answer;
    const std::vector<Bundle> bundles=make_bundles(p);assert(!bundles.empty());size_t tabu_size=0;int max_domain=0;
    for(const auto&bundle:bundles){tabu_size+=size_t(p.k)*bundle.values.size();max_domain=std::max(max_domain,int(bundle.values.size()));}
    #pragma omp parallel num_threads(threads)
    {
        Rng rng(seed+1000003ULL*omp_get_thread_num());State z(p.V,std::vector<int>(p.k));
        std::vector<std::vector<uint8_t>> cov(p.n,std::vector<uint8_t>(S));
        std::vector<int> count(S),weight(S,1),missing,tabu(tabu_size),cost(max_domain),raw(max_domain);
        auto save=[&](int misses){
            if(misses<global_best){
                #pragma omp critical(graph_overlap_best)
                {if(misses<global_best){global_best=misses;answer.state=z;answer.misses=misses;std::printf("GRAPH t=%d q=%d n=%d k=%d graph=%s best_miss=%d sec=%.2f\n",p.t,p.q,p.n,p.k,p.graph.c_str(),misses,elapsed());std::fflush(stdout);}}
            }if(misses==0)found=true;
        };
        for(int restart=0;!found&&elapsed()<seconds;restart++){
            for(int v=0;v<p.V;v++)for(int c=0;c<p.k;c++)z[v][c]=(!initial.empty()&&initial[v][c]>=0)?initial[v][c]:rng.pick(p.q);
            if(!initial.empty()&&(restart>0||omp_get_thread_num()>0))for(int a=0;a<2+restart%8+omp_get_thread_num()%4;a++)z[rng.pick(p.V)][rng.pick(p.k)]=rng.pick(p.q);
            std::fill(count.begin(),count.end(),0);std::fill(weight.begin(),weight.end(),1);std::fill(tabu.begin(),tabu.end(),0);
            for(int r=0;r<p.n;r++)for(int i=0;i<S;i++){cov[r][i]=p.covers(z,r,p.sets[i]);count[i]+=cov[r][i];}
            int misses=0;for(int x:count)misses+=(x==0);int best=misses,stale=0;save(misses);
            for(int iter=1;!found&&stale<2000&&elapsed()<seconds;iter++){
                missing.clear();for(int i=0;i<S;i++)if(count[i]==0)missing.push_back(i);if(missing.empty()){save(0);break;}
                int chosen=missing[rng.pick(int(missing.size()))];
                int bv=-1,bc=-1,bvalue=-1,bdelta=0,braw=0,ties=0;
                // Randomize variable order and consider all variables touched by
                // the chosen bad t-set. Each candidate update is exact.
                std::vector<int> order(bundles.size());std::iota(order.begin(),order.end(),0);
                for(int j=int(order.size())-1;j>0;j--)std::swap(order[j],order[rng.pick(j+1)]);
                for(int j=0;j<p.t;j++)for(int bundle_index:order){
                    const Bundle&bundle=bundles[bundle_index];int P=int(bundle.values.size());
                    int c=p.sets[chosen][j],old=bundle.current(p,z,c);std::fill(cost.begin(),cost.begin()+P,0);std::fill(raw.begin(),raw.begin()+P,0);
                    for(int i:p.incident[c]){
                        int unaffected=count[i];for(int r:bundle.components)unaffected-=cov[r][i];
                        if(unaffected>0)continue;
                        if(bundle.variables.size()==1){int value=p.forbidden_value(z,bundle.variables[0],c,p.sets[i]);if(value>=0){cost[value]+=weight[i];raw[value]++;}}
                        else {const auto*forbidden=bundle.forbidden(p,z,c,p.sets[i]);if(forbidden)for(int value:*forbidden){cost[value]+=weight[i];raw[value]++;}}
                        // All-values failures cancel from every delta.
                    }
                    for(int value=0;value<P;value++)if(value!=old){
                        int delta=cost[value]-cost[old],dr=raw[value]-raw[old];
                        if(tabu[bundle.tabu_offset+size_t(c)*P+value]>iter&&misses+dr>=best)continue;
                        if(bv<0||delta<bdelta||(delta==bdelta&&dr<braw)){bv=bundle_index;bc=c;bvalue=value;bdelta=delta;braw=dr;ties=1;}
                        else if(delta==bdelta&&dr==braw&&rng.pick(++ties)==0){bv=bundle_index;bc=c;bvalue=value;}
                    }
                }
                if(bv<0)break;const Bundle&bundle=bundles[bv];int old=bundle.current(p,z,bc);bundle.assign(z,bc,bvalue);tabu[bundle.tabu_offset+size_t(bc)*bundle.values.size()+old]=iter+7+rng.pick(13);
                for(int i:p.incident[bc])for(int r:bundle.components){int nc=p.covers(z,r,p.sets[i]);count[i]+=nc-cov[r][i];cov[r][i]=uint8_t(nc);}
                misses+=braw;
                if((iter&31)==0){int actual=0;for(int x:count)actual+=(x==0);assert(actual==misses);}
                save(misses);if(misses<best){best=misses;stale=0;}else stale++;
                if(bdelta>=0&&iter%5==0)for(int i:missing)weight[i]++;
                if(iter%200==0)for(int&w:weight)if(w>1)w--;
            }
        }
    }return answer;
}

static int global_function_rank(const Problem&p,const State&z){
    State a(p.V+1,std::vector<int>(p.k,1));for(int v=0;v<p.V;v++)a[v+1]=z[v];
    int rank=0;
    for(int c=0;c<p.k&&rank<int(a.size());c++){
        int r=rank;while(r<int(a.size())&&a[r][c]==0)r++;if(r==int(a.size()))continue;
        std::swap(a[r],a[rank]);int iv=p.f.inv[a[rank][c]];
        for(int j=c;j<p.k;j++)a[rank][j]=p.f.mul[a[rank][j]][iv];
        for(int i=rank+1;i<int(a.size());i++)if(a[i][c]){int factor=a[i][c];for(int j=c;j<p.k;j++)a[i][j]=p.f.sub[a[i][j]][p.f.mul[factor][a[rank][j]]];}
        rank++;
    }return rank;
}
static size_t develop(const Problem&p,const State&z,const std::string&path){
    int qt=1;for(int i=0;i<p.t;i++)qt*=p.q;
    std::unordered_set<std::string> seen;seen.reserve(size_t(p.n)*qt);std::vector<std::string> rows;rows.reserve(size_t(p.n)*qt);
    for(int r=0;r<p.n;r++)for(int code=0;code<qt;code++){
        Vector x{};int value=code;for(int j=0;j<p.t;j++){x[j]=value%p.q;value/=p.q;}
        std::string row(p.k,'\0');for(int c=0;c<p.k;c++){int y=x[0];for(int j=0;j<p.dim;j++)y=p.f.add[y][p.f.mul[x[j+1]][z[p.vars[r][j]][c]]];row[c]=char(y);}
        if(seen.insert(row).second)rows.push_back(std::move(row));
    }
    std::ofstream out(path);if(!out)throw std::runtime_error("Cannot write array "+path);
    out<<"# graph-overlap affine CPHF: "<<p.graph<<", exact rank cover; duplicate evaluation rows removed\n";
    for(const auto&row:rows){for(int c=0;c<p.k;c++){if(c)out<<' ';out<<int(static_cast<unsigned char>(row[c]));}out<<'\n';}
    out.close();if(!out)throw std::runtime_error("Failed while writing array");
    long long predicted=1LL*p.n*(qt-p.q)+p.q-1LL*p.edges.size()*(p.q*p.q-p.q);
    int rank=global_function_rank(p,z);
    std::printf("DEVELOP actual_N=%zu graph_generic_N=%lld global_function_rank=%d/%d\n",rows.size(),predicted,rank,p.V+1);
    if(rank==p.V+1)assert(static_cast<long long>(rows.size())==predicted);
    return rows.size();
}
int main(int argc,char**argv){
    if(argc<9){std::fprintf(stderr,"Usage: %s t q n k graph seconds threads output_file [seed] [init_state]\n",argv[0]);return 2;}
    try{
        int t=std::atoi(argv[1]),q=std::atoi(argv[2]),n=std::atoi(argv[3]),k=std::atoi(argv[4]);std::string graph=argv[5];
        double seconds=std::atof(argv[6]);int threads=std::atoi(argv[7]);std::string path=argv[8];uint64_t seed=argc>9?std::strtoull(argv[9],nullptr,10):20261212ULL;
        Problem p(t,q,n,k,graph);State initial=load_state(p,argc>10?argv[10]:"");
        std::printf("GRAPH_INIT t=%d q=%d n=%d k=%d graph=%s edges=%zu variables=%d tsets=%zu\n",t,q,n,k,graph.c_str(),p.edges.size(),p.V,p.sets.size());std::fflush(stdout);
        Result result=solve(p,seconds,threads,seed,initial);if(result.state.empty())return 1;
        save_state(p,result.state,path+".state",result.misses);
        if(result.misses!=0){std::printf("NO_COVER best_miss=%d state=%s.state\n",result.misses,path.c_str());return 1;}
        for(const TSet&s:p.sets){bool good=false;for(int r=0;r<p.n;r++)good|=p.covers(result.state,r,s);if(!good)throw std::runtime_error("Exact final rank verification failed");}
        size_t N=develop(p,result.state,path);std::printf("SAVED_VALID %s N=%zu t=%d k=%d v=%d\n",path.c_str(),N,t,k,q);return 0;
    }catch(const std::exception&e){std::fprintf(stderr,"ERROR: %s\n",e.what());return 2;}
}
