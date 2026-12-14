// Projective Singer-cycle homogeneous covering perfect hash families.
// Independent Codex implementation, 2026-12-12; no published arrays are inputs.
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 projective_cyclic.cpp -o projective_cyclic
// CLI: projective_cyclic t q d B n seconds min_k threads out_dir [seed]
// d divides L=(q^t-1)/(q-1), B orbits of d columns, n components.
// Every t columns independent in some component => CA(n*(q^t-1)+1;t,k,q).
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
#include <string>
#include <vector>

struct Field {
    int q;
    int add[16][16]{}, sub[16][16]{}, mul[16][16]{}, inv[16]{};
    explicit Field(int order):q(order) {
        assert(q==2||q==3||q==4||q==5||q==7||q==8||q==9||q==11||q==13);
        int p=q,d=1,poly=0;
        if(q==4){p=2;d=2;poly=7;}if(q==8){p=2;d=3;poly=11;}if(q==9){p=3;d=2;poly=10;}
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
using Point=std::array<int,6>;
using Columns=std::array<uint16_t,6>;
using Matrix=std::vector<std::vector<int>>;
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed):s(seed?seed:1){}
    uint64_t next(){s^=s>>12;s^=s<<25;s^=s>>27;return s*2685821657736338717ULL;}
    int pick(int n){assert(n>0);return int(next()%uint64_t(n));}
};

struct Geometry {
    int t,q,qt,L;
    Field f;
    std::vector<Point> points;
    std::vector<int> polynomial;
    Geometry(int strength,int order):t(strength),q(order),qt(1),L(0),f(q) {
        assert(t>=4 && t<=6);for(int i=0;i<t;i++)qt*=q;L=(qt-1)/(q-1);
        std::vector<int> seen(qt,-1);std::vector<Point> trial;trial.reserve(L);
        bool found=false;
        // A regular companion-matrix orbit on all projective points is itself
        // the required Singer action. Verify it directly, rather than assuming
        // an unverified irreducible/primitive-polynomial table.
        for(int code=1;code<qt && !found;code++){
            std::vector<int> coeff(t);int x=code;for(int j=0;j<t;j++){coeff[j]=x%q;x/=q;}if(coeff[0]==0)continue;
            std::fill(seen.begin(),seen.end(),-1);trial.clear();Point v{};v[0]=1;
            bool good=true;
            for(int step=0;step<L;step++){
                Point normalized=normalize(v);int key=encode(normalized);
                if(seen[key]>=0){good=false;break;}seen[key]=step;trial.push_back(normalized);
                Point next{};int high=v[t-1];next[0]=f.sub[0][f.mul[high][coeff[0]]];
                for(int j=1;j<t;j++)next[j]=f.sub[v[j-1]][f.mul[high][coeff[j]]];v=next;
            }
            if(good && encode(normalize(v))==encode(trial.front())){points=trial;polynomial=coeff;found=true;}
        }
        assert(found && int(points.size())==L);
        std::printf("SINGER t=%d q=%d projective_points=%d polynomial=",t,q,L);for(int x:polynomial)std::printf("%d,",x);std::printf("1\n");std::fflush(stdout);
    }
    int encode(const Point &v)const {int result=0,scale=1;for(int j=0;j<t;j++){result+=v[j]*scale;scale*=q;}return result;}
    Point normalize(Point v)const {int j=0;while(j<t && v[j]==0)j++;assert(j<t);int iv=f.inv[v[j]];for(int k=0;k<t;k++)v[k]=f.mul[v[k]][iv];return v;}
    bool independent(const int *indices)const {
        int a[6][6]{};for(int i=0;i<t;i++)for(int j=0;j<t;j++)a[i][j]=points[indices[i]][j];
        for(int c=0;c<t;c++){
            int pivot=c;while(pivot<t && a[pivot][c]==0)pivot++;if(pivot==t)return false;
            if(pivot!=c)for(int j=c;j<t;j++)std::swap(a[pivot][j],a[c][j]);
            int iv=f.inv[a[c][c]];
            for(int i=c+1;i<t;i++)if(a[i][c]){int factor=f.mul[a[i][c]][iv];for(int j=c+1;j<t;j++)a[i][j]=f.sub[a[i][j]][f.mul[factor][a[c][j]]];}
        }return true;
    }
};

struct Search {
    const Geometry &g;
    int d,B,n,k,step;
    std::vector<int> multipliers;
    std::vector<Columns> constraints;
    std::vector<int> within;
    std::vector<std::vector<int>> incidence;
    Search(const Geometry &geometry,int orbit_size,int blocks,int components):g(geometry),d(orbit_size),B(blocks),n(components),k(d*B),step(g.L/d),incidence(B){
        assert(d>=2 && g.L%d==0 && k<65536 && n>=1 && B>=1);
        for(int m=1;m<d;m++)if(std::gcd(m,d)==1)multipliers.push_back(m);
        Columns set{};
        for(int b=0;b<B;b++){
            int first=b*d;set[0]=uint16_t(first);
            std::function<void(int,int)> rec=[&](int start,int depth){
                if(depth==g.t){
                    // Canonical under the diagonal cyclic column shift. Only
                    // members of the first occupied block can become its zero.
                    for(int j=1;j<g.t && set[j]/d==b;j++){
                        int shift=set[j]%d;Columns rotated=set;
                        for(int x=0;x<g.t;x++)rotated[x]=uint16_t((set[x]/d)*d+(set[x]%d-shift+d)%d);
                        std::sort(rotated.begin(),rotated.begin()+g.t);
                        if(std::lexicographical_compare(rotated.begin(),rotated.begin()+g.t,set.begin(),set.begin()+g.t))return;
                    }
                    int index=int(constraints.size());constraints.push_back(set);
                    if(set[g.t-1]/d==b)within.push_back(index);
                    int prev=-1;for(int j=0;j<g.t;j++){int block=set[j]/d;if(block!=prev){incidence[block].push_back(index);prev=block;}}
                    return;
                }
                for(int c=start;c<=k-(g.t-depth);c++){set[depth]=uint16_t(c);rec(c+1,depth+1);}
            };rec(first+1,1);
        }
        assert(!constraints.empty());
        std::printf("CONSTRAINTS k=%d canonical=%zu within=%zu d=%d B=%d n=%d\n",k,constraints.size(),within.size(),d,B,n);std::fflush(stdout);
    }
    int point(int col,int m,const std::vector<int> &offset,int replace_b=-1,int replace_v=0)const {
        int block=col/d,off=block==replace_b?replace_v:offset[block];return (off+int((long long)(col%d)*m%d)*step)%g.L;
    }
    bool covered(const Columns &s,int m,const std::vector<int>&offset,int replace_b=-1,int replace_v=0)const {
        int p[6];for(int j=0;j<g.t;j++)p[j]=point(s[j],m,offset,replace_b,replace_v);return g.independent(p);
    }
};
struct Candidate {
    std::vector<int> muls;
    Matrix offsets;
    int missing=0;
};

static Candidate find_candidate(const Search &p,double seconds,int threads,uint64_t seed){
    auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    int S=int(p.constraints.size());Candidate best;std::atomic<int> best_miss(S+1);std::atomic<bool> found(false);
    #pragma omp parallel num_threads(threads)
    {
        Rng rng(seed+1000003ULL*omp_get_thread_num());
        Candidate cur;cur.muls.resize(p.n);cur.offsets.assign(p.n,std::vector<int>(p.B));
        std::vector<std::vector<uint8_t>> cov(p.n,std::vector<uint8_t>(S));
        std::vector<int> count(S),weights(S,1),missing,active,tabu(size_t(p.n)*p.B*p.g.L,0);
        auto save=[&](int misses){
            if(misses<best_miss){
                #pragma omp critical(projective_best)
                {if(misses<best_miss){best=cur;best.missing=misses;best_miss=misses;std::printf("PROJECTIVE best_miss=%d sec=%.2f\n",misses,elapsed());std::fflush(stdout);}}
            }
            if(misses==0)found=true;
        };
        for(int restart=0;!found && elapsed()<seconds;restart++){
            // Start with multipliers that cover the within-orbit constraints.
            // Their rank behavior is independent of the orbit offsets.
            int best_within=int(p.within.size())+1;std::vector<int> best_mul(p.n,1),zero(p.B,0);
            int tries=p.B==1?1000000:std::max(50,500/p.n);
            for(int attempt=0;attempt<tries && !found && elapsed()<seconds;attempt++){
                cur.muls[0]=1;for(int r=1;r<p.n;r++)cur.muls[r]=p.multipliers[rng.pick(int(p.multipliers.size()))];
                int miss=0;
                for(int i:p.within){bool ok=false;for(int r=0;r<p.n;r++)if(p.covered(p.constraints[i],cur.muls[r],zero)){ok=true;break;}if(!ok)miss++;if(miss>=best_within)break;}
                if(miss<best_within){best_within=miss;best_mul=cur.muls;if(miss==0)break;}
            }
            cur.muls=best_mul;
            for(int r=0;r<p.n;r++){cur.offsets[r][0]=0;for(int b=1;b<p.B;b++)cur.offsets[r][b]=rng.pick(p.g.L);}
            std::fill(count.begin(),count.end(),0);std::fill(weights.begin(),weights.end(),1);std::fill(tabu.begin(),tabu.end(),0);
            for(int r=0;r<p.n;r++)for(int i=0;i<S;i++){cov[r][i]=p.covered(p.constraints[i],cur.muls[r],cur.offsets[r]);count[i]+=cov[r][i];}
            int misses=0;for(int x:count)misses+=(x==0);save(misses);
            if(p.B==1)continue;
            int local_best=misses,stale=0;
            for(int iter=1;!found && stale<150 && elapsed()<seconds;iter++){
                missing.clear();for(int i=0;i<S;i++)if(count[i]==0)missing.push_back(i);if(missing.empty()){save(0);break;}
                int which=missing[rng.pick(int(missing.size()))];const Columns &s=p.constraints[which];
                std::vector<int> blocks;for(int j=0;j<p.g.t;j++)if(s[j]/p.d && (j==0 || s[j]/p.d!=s[j-1]/p.d))blocks.push_back(s[j]/p.d);
                int br=-1,bb=-1,bv=-1,bdelta=0,braw=0,ties=0;
                for(int b:blocks)for(int r=0;r<p.n;r++){
                    active.clear();int oldcost=0,oldraw=0;
                    for(int i:p.incidence[b])if(count[i]==cov[r][i]){active.push_back(i);if(!cov[r][i]){oldcost+=weights[i];oldraw++;}}
                    int old=cur.offsets[r][b];
                    // A random stride samples up to 128 offsets; all offsets are
                    // explored over repeated moves without an L-fold slowdown.
                    int stride=std::max(1,p.g.L/128),begin=rng.pick(stride);
                    for(int v=begin;v<p.g.L;v+=stride)if(v!=old){
                        int cost=0,raw=0;
                        for(int i:active)if(!p.covered(p.constraints[i],cur.muls[r],cur.offsets[r],b,v)){cost+=weights[i];raw++;}
                        int delta=cost-oldcost,dr=raw-oldraw;
                        if(tabu[(size_t(r)*p.B+b)*p.g.L+v]>iter && misses+dr>=local_best)continue;
                        if(br<0 || delta<bdelta || (delta==bdelta && dr<braw)){br=r;bb=b;bv=v;bdelta=delta;braw=dr;ties=1;}
                        else if(delta==bdelta && dr==braw && rng.pick(++ties)==0){br=r;bb=b;bv=v;}
                    }
                }
                if(br<0)break;
                int old=cur.offsets[br][bb];cur.offsets[br][bb]=bv;tabu[(size_t(br)*p.B+bb)*p.g.L+old]=iter+5+rng.pick(10);
                for(int i:p.incidence[bb]){int nc=p.covered(p.constraints[i],cur.muls[br],cur.offsets[br]);count[i]+=nc-cov[br][i];cov[br][i]=uint8_t(nc);}
                misses+=braw;
                if((iter&31)==0){int check=0;for(int x:count)check+=(x==0);assert(check==misses);}
                save(misses);
                if(misses<local_best){local_best=misses;stale=0;}else stale++;
                if(bdelta>=0 && iter%5==0)for(int i:missing)weights[i]++;
            }
        }
    }
    return best;
}

static Matrix expand(const Search&p,const Candidate&c){
    assert(int(c.muls.size())==p.n);Matrix M(p.n,std::vector<int>(p.k));
    for(int r=0;r<p.n;r++)for(int col=0;col<p.k;col++)M[r][col]=p.point(col,c.muls[r],c.offsets[r]);return M;
}
static bool full_covered(const Geometry&g,const Matrix&M,const Columns&s){
    int p[6];for(const auto&row:M){for(int j=0;j<g.t;j++)p[j]=row[s[j]];if(g.independent(p))return true;}return false;
}
static std::vector<int> delete_uncovered(const Geometry&g,const Matrix&M,int threads){
    int k=int(M[0].size());std::vector<Columns> uncovered;
    #pragma omp parallel num_threads(threads)
    {
        std::vector<Columns> local;Columns set{};
        #pragma omp for schedule(dynamic,1)
        for(int first=0;first<=k-g.t;first++){
            set[0]=uint16_t(first);
            std::function<void(int,int)> rec=[&](int start,int depth){
                if(depth==g.t){if(!full_covered(g,M,set))local.push_back(set);return;}
                for(int c=start;c<=k-(g.t-depth);c++){set[depth]=uint16_t(c);rec(c+1,depth+1);}
            };rec(first+1,1);
        }
        #pragma omp critical(projective_uncovered)
        {uncovered.insert(uncovered.end(),local.begin(),local.end());}
    }
    std::printf("FULL_RANK_SCAN k=%d uncovered=%zu\n",k,uncovered.size());std::fflush(stdout);
    const std::vector<Columns> original_uncovered=uncovered;
    std::vector<uint8_t> deleted(k,0);
    while(!uncovered.empty()){
        std::vector<int> degree(k,0);for(const auto&s:uncovered)for(int j=0;j<g.t;j++)degree[s[j]]++;
        int c=int(std::max_element(degree.begin(),degree.end())-degree.begin());assert(degree[c]>0);deleted[c]=1;
        uncovered.erase(std::remove_if(uncovered.begin(),uncovered.end(),[&](const Columns&s){for(int j=0;j<g.t;j++)if(s[j]==c)return true;return false;}),uncovered.end());
    }
    // Later deletions can make an early greedy choice redundant. Restore each
    // such column while retaining a hitting set for every original bad t-set.
    for(int c=0;c<k;c++)if(deleted[c]){
        bool necessary=false;
        for(const auto&s:original_uncovered){
            bool contains=false,other_deleted=false;
            for(int j=0;j<g.t;j++){contains|=(s[j]==c);other_deleted|=(s[j]!=c && deleted[s[j]]);}
            if(contains && !other_deleted){necessary=true;break;}
        }
        if(!necessary)deleted[c]=0;
    }
    std::vector<int> kept;for(int c=0;c<k;c++)if(!deleted[c])kept.push_back(c);return kept;
}
static void verify_kept(const Geometry&g,const Matrix&M,const std::vector<int>&kept){
    Columns set{};int k=int(kept.size());
    std::function<void(int,int)> rec=[&](int start,int depth){
        if(depth==g.t){assert(full_covered(g,M,set));return;}
        for(int c=start;c<=k-(g.t-depth);c++){set[depth]=uint16_t(kept[c]);rec(c+1,depth+1);}
    };rec(0,0);
}
static std::string write_array(const Search&p,const Candidate&c,const Matrix&M,const std::vector<int>&kept,const std::string&dir){
    int k=int(kept.size());long long N=1LL*p.n*(p.g.qt-1)+1;
    std::string path=dir+"/t"+std::to_string(p.g.t)+"_k"+std::to_string(k)+"_v"+std::to_string(p.g.q)+"__projective_d"+std::to_string(p.d)+"_B"+std::to_string(p.B)+"_n"+std::to_string(p.n)+"_N"+std::to_string(N)+".txt";
    std::ofstream out(path);assert(out);out<<"# projective Singer-cycle CPHF; shared all-zero row; homogeneous rank verified\n";
    out<<"# multipliers";for(int x:c.muls)out<<' '<<x;out<<'\n';
    for(int r=0;r<p.n;r++){out<<"# component "<<r<<" points";for(int col:kept)out<<' '<<M[r][col];out<<'\n';}
    for(int i=0;i<k;i++){if(i)out<<' ';out<<0;}out<<'\n';
    for(int r=0;r<p.n;r++)for(int code=1;code<p.g.qt;code++){
        Point x{};int value=code;for(int j=0;j<p.g.t;j++){x[j]=value%p.g.q;value/=p.g.q;}
        for(int i=0;i<k;i++){const Point&v=p.g.points[M[r][kept[i]]];int y=0;for(int j=0;j<p.g.t;j++)y=p.g.f.add[y][p.g.f.mul[x[j]][v[j]]];if(i)out<<' ';out<<y;}out<<'\n';
    }
    out.close();assert(out);return path;
}
int main(int argc,char**argv){
    if(argc<10){std::fprintf(stderr,"Usage: %s t q d B n seconds min_k threads out_dir [seed]\n",argv[0]);return 2;}
    int t=std::atoi(argv[1]),q=std::atoi(argv[2]),d=std::atoi(argv[3]),B=std::atoi(argv[4]),n=std::atoi(argv[5]);
    double seconds=std::atof(argv[6]);int min_k=std::atoi(argv[7]),threads=std::atoi(argv[8]);uint64_t seed=argc>10?std::strtoull(argv[10],nullptr,10):20261212ULL;
    Geometry geometry(t,q);Search search(geometry,d,B,n);Candidate candidate=find_candidate(search,seconds,threads,seed);
    if(candidate.muls.empty()){std::fprintf(stderr,"No initialized candidate before time limit\n");return 1;}
    Matrix M=expand(search,candidate);std::vector<int> kept=delete_uncovered(geometry,M,threads);
    std::printf("RESULT t=%d q=%d d=%d B=%d n=%d initial_k=%d kept_k=%zu min_save=%d\n",t,q,d,B,n,search.k,kept.size(),min_k);std::fflush(stdout);
    if(int(kept.size())<min_k)return 1;
    verify_kept(geometry,M,kept);std::string path=write_array(search,candidate,M,kept,argv[9]);
    std::printf("SAVED_VALID %s\n",path.c_str());return 0;
}
