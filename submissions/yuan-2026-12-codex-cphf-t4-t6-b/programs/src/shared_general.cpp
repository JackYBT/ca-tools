// Shared-two-coordinate homogeneous CPHF, constructed independently by Codex.
// CLI: shared2 t q n k seconds threads output_file [seed]
// The first two homogeneous coordinates of each column are fixed across all
// components. A successful rank cover develops to n*(q^t-q^2)+q^2 rows.
// The q+1 projective labels are balanced; every class has at most t-1 columns.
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
#include <unordered_map>
#include <vector>

struct Field {
    int q;
    int add[32][32]{}, sub[32][32]{}, mul[32][32]{}, inv[32]{};
    explicit Field(int order):q(order) {
        assert(q==2 || q==3 || q==4 || q==5 || q==7 || q==8 || q==9 || q==11 || q==13 || q==16 || q==17 || q==19 || q==23 || q==25);
        int p=q, d=1, poly=0;
        if(q==4){p=2;d=2;poly=7;}
        if(q==8){p=2;d=3;poly=11;}
        if(q==9){p=3;d=2;poly=10;}
        if(q==16){p=2;d=4;poly=19;}if(q==25){p=5;d=2;poly=27;}
        for(int a=0;a<q;a++)for(int b=0;b<q;b++) {
            if(d==1){add[a][b]=(a+b)%p;sub[a][b]=(a-b+p)%p;mul[a][b]=a*b%p;continue;}
            int aa[4]{},bb[4]{},cc[8]{},pp[5]{};
            int x=a,y=b,z=poly;
            for(int i=0;i<d;i++){aa[i]=x%p;x/=p;bb[i]=y%p;y/=p;}
            for(int i=0;i<=d;i++){pp[i]=z%p;z/=p;}
            int av=0,sv=0,scale=1;
            for(int i=0;i<d;i++){av+=scale*((aa[i]+bb[i])%p);sv+=scale*((aa[i]-bb[i]+p)%p);scale*=p;}
            add[a][b]=av;sub[a][b]=sv;
            for(int i=0;i<d;i++)for(int j=0;j<d;j++)cc[i+j]=(cc[i+j]+aa[i]*bb[j])%p;
            for(int i=2*d-2;i>=d;i--)for(int j=0;j<=d;j++)cc[i-d+j]=(cc[i-d+j]-cc[i]*pp[j]%p+p)%p;
            int mv=0;scale=1;for(int i=0;i<d;i++){mv+=scale*cc[i];scale*=p;}mul[a][b]=mv;
        }
        for(int a=1;a<q;a++){for(int b=1;b<q;b++)if(mul[a][b]==1)inv[a]=b;assert(inv[a]);}
    }
};
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t s):state(s?s:1){}
    uint64_t next(){state^=state>>12;state^=state<<25;state^=state>>27;return state*2685821657736338717ULL;}
    int pick(int n){return int(next()%uint64_t(n));}
};
using Vec=std::array<int,6>;
using Set=std::array<int,6>;
using Matrix=std::vector<std::vector<int>>;

struct Problem {
    int t,q,n,k,shared,dim,P;
    Field f;
    std::vector<Vec> tail, labels;
    std::vector<Set> sets;
    std::vector<std::vector<int>> incident;
    std::unordered_map<int,std::vector<int>> forbidden;
    Problem(int strength,int order,int components,int columns,int share,const std::string &heads):t(strength),q(order),n(components),k(columns),shared(share),dim(t-share),P(1),f(q),labels(k),incident(k) {
        assert(t>=4 && t<=6 && n>=1 && k>=t && shared>=1 && shared<t);
        for(int i=0;i<dim;i++)P*=q;
        tail.resize(P);
        for(int v=0;v<P;v++){int x=v;for(int j=0;j<dim;j++){tail[v][j]=x%q;x/=q;}}
        if(heads.empty()) {
            assert(shared==2 && k<=(q+1)*(t-1));
            for(int c=0;c<k;c++){int g=c%(q+1);labels[c][0]=(g==q?0:1);labels[c][1]=(g==q?1:g);}
        } else {
            std::ifstream input(heads);assert(input);
            for(int c=0;c<k;c++)for(int j=0;j<shared;j++){input>>labels[c][j];assert(input && labels[c][j]>=0 && labels[c][j]<q);}
        }
        Set current{};
        std::function<void(int,int)> rec=[&](int start,int depth){
            if(depth==t){int i=int(sets.size());sets.push_back(current);for(int j=0;j<t;j++)incident[current[j]].push_back(i);return;}
            for(int c=start;c<=k-(t-depth);c++){current[depth]=c;rec(c+1,depth+1);}
        };rec(0,0);
        // Canonical nonzero normals on the variable tail coordinates.
        for(int normal=1;normal<P;normal++){
            int first=0;while(tail[normal][first]==0)first++;
            if(tail[normal][first]!=1)continue;
            for(int rhs=0;rhs<q;rhs++){
                auto &v=forbidden[normal*q+rhs];
                for(int p=0;p<P;p++){int dot=0;for(int j=0;j<dim;j++)dot=f.add[dot][f.mul[tail[normal][j]][tail[p][j]]];if(dot==rhs)v.push_back(p);}
            }
        }
    }
    Vec point(int c,int p)const {Vec v=labels[c];for(int j=0;j<dim;j++)v[j+shared]=tail[p][j];return v;}
    // Null vector for the other t-1 homogeneous columns; false means dependent.
    bool normal(const Matrix&M,int r,const Set&s,int excluded,Vec &h)const {
        int a[6][6]{}, piv[6]{}, rows=0;
        for(int j=0;j<t;j++)if(s[j]!=excluded){Vec v=point(s[j],M[r][s[j]]);for(int d=0;d<t;d++)a[rows][d]=v[d];rows++;}
        int rank=0;
        for(int c=0;c<t && rank<rows;c++){
            int i=rank;while(i<rows && a[i][c]==0)i++;if(i==rows)continue;
            for(int j=c;j<t;j++)std::swap(a[i][j],a[rank][j]);
            int iv=f.inv[a[rank][c]];for(int j=c;j<t;j++)a[rank][j]=f.mul[a[rank][j]][iv];
            for(int u=0;u<rows;u++)if(u!=rank && a[u][c]){int scale=a[u][c];for(int j=c;j<t;j++)a[u][j]=f.sub[a[u][j]][f.mul[scale][a[rank][j]]];}
            piv[rank++]=c;
        }
        if(rank<rows)return false;
        bool isp[6]{};for(int i=0;i<rank;i++)isp[piv[i]]=true;
        int free=0;while(isp[free])free++;
        h.fill(0);h[free]=1;for(int i=0;i<rank;i++)h[piv[i]]=f.sub[0][a[i][free]];
        return true;
    }
    bool covers(const Matrix&M,int r,const Set&s)const {
        Vec h;if(!normal(M,r,s,s[0],h))return false;
        Vec v=point(s[0],M[r][s[0]]);int dot=0;for(int j=0;j<t;j++)dot=f.add[dot][f.mul[h[j]][v[j]]];return dot!=0;
    }
    // -2 = every candidate fails, -1 = every candidate covers; otherwise a key.
    int forbidden_key(const Matrix&M,int r,const Set&s,int c)const {
        Vec h;if(!normal(M,r,s,c,h))return -2;
        int rhs=0;for(int j=0;j<shared;j++)rhs=f.add[rhs][f.mul[h[j]][labels[c][j]]];rhs=f.sub[0][rhs];
        int d=shared;while(d<t && h[d]==0)d++;
        if(d==t)return rhs==0?-2:-1;
        int iv=f.inv[h[d]],code=0,scale=1;
        for(int j=shared;j<t;j++){code+=scale*f.mul[h[j]][iv];scale*=q;}
        return code*q+f.mul[rhs][iv];
    }
};

static bool solve(const Problem &p,double seconds,int threads,uint64_t seed,Matrix &answer,const Matrix &initial) {
    auto start=std::chrono::steady_clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    std::atomic<bool> found(false);std::atomic<int> global_best(int(p.sets.size()));
    #pragma omp parallel num_threads(threads)
    {
        Rng rng(seed+100003ULL*omp_get_thread_num());
        int S=int(p.sets.size());
        Matrix M(p.n,std::vector<int>(p.k));
        std::vector<std::vector<uint8_t>> cov(p.n,std::vector<uint8_t>(S));
        std::vector<int> count(S),weight(S,1),tabu(size_t(p.n)*p.k*p.P),cost(p.P),raw(p.P),missing;
        for(int restart=0;!found && elapsed()<seconds;restart++){
            for(int r=0;r<p.n;r++)for(int c=0;c<p.k;c++)M[r][c]=(restart==0 && r<int(initial.size()) && c<int(initial[r].size()))?initial[r][c]:rng.pick(p.P);
            std::fill(count.begin(),count.end(),0);std::fill(weight.begin(),weight.end(),1);std::fill(tabu.begin(),tabu.end(),0);
            for(int r=0;r<p.n;r++)for(int i=0;i<S;i++){cov[r][i]=p.covers(M,r,p.sets[i]);count[i]+=cov[r][i];}
            int misses=0;for(int x:count)misses+=(x==0);
            int best=misses,stale=0;
            for(int iter=1;!found && stale<1500 && elapsed()<seconds;iter++){
                if(misses<global_best){
                    #pragma omp critical(shared2_best)
                    {if(misses<global_best){global_best=misses;answer=M;std::printf("SHARED2 t=%d q=%d n=%d k=%d best_miss=%d sec=%.2f\n",p.t,p.q,p.n,p.k,misses,elapsed());std::fflush(stdout);}}
                }
                if(misses==0){
                    #pragma omp critical(shared2_best)
                    {if(!found){answer=M;found=true;}}
                    break;
                }
                missing.clear();for(int i=0;i<S;i++)if(count[i]==0)missing.push_back(i);
                int chosen=missing[rng.pick(int(missing.size()))];
                int br=-1,bc=-1,bv=-1,bd=0,braw=0,ties=0;
                for(int j=0;j<p.t;j++)for(int r=0;r<p.n;r++){
                    int c=p.sets[chosen][j],old=M[r][c];
                    std::fill(cost.begin(),cost.end(),0);std::fill(raw.begin(),raw.end(),0);
                    int fixedcost=0,fixedraw=0;
                    for(int i:p.incident[c])if(count[i]==cov[r][i]){
                        int key=p.forbidden_key(M,r,p.sets[i],c);
                        if(key==-2){fixedcost+=weight[i];fixedraw++;}
                        else if(key>=0){const auto &bad=p.forbidden.at(key);for(int x:bad){cost[x]+=weight[i];raw[x]++;}}
                    }
                    (void)fixedcost;(void)fixedraw;
                    for(int v=0;v<p.P;v++)if(v!=old){
                        int delta=cost[v]-cost[old],dr=raw[v]-raw[old];
                        int tv=tabu[(size_t(r)*p.k+c)*p.P+v];
                        if(tv>iter && misses+dr>=best)continue;
                        if(br<0 || delta<bd || (delta==bd && dr<braw)){br=r;bc=c;bv=v;bd=delta;braw=dr;ties=1;}
                        else if(delta==bd && dr==braw && rng.pick(++ties)==0){br=r;bc=c;bv=v;}
                    }
                }
                if(br<0)break;
                int old=M[br][bc];M[br][bc]=bv;
                tabu[(size_t(br)*p.k+bc)*p.P+old]=iter+7+rng.pick(13);
                for(int i:p.incident[bc]){int nc=p.covers(M,br,p.sets[i]);count[i]+=nc-cov[br][i];cov[br][i]=uint8_t(nc);}
                misses+=braw;
                if((iter&63)==0){int check=0;for(int x:count)check+=(x==0);assert(check==misses);}
                if(misses<best){best=misses;stale=0;}else stale++;
                if(bd>=0 && iter%5==0)for(int i:missing)weight[i]++;
                if(iter%200==0)for(int &w:weight)if(w>1)w--;
            }
        }
    }
    return found;
}

static void write_array(const Problem &p,const Matrix &M,const std::string &path) {
    std::ofstream out(path);assert(out);
    auto write=[&](int component,const Vec &x){
        for(int c=0;c<p.k;c++){
            Vec v=p.point(c,M[component][c]);int value=0;
            for(int j=0;j<p.t;j++)value=p.f.add[value][p.f.mul[v[j]][x[j]]];
            if(c)out<<' ';out<<value;
        }out<<'\n';
    };
    int Q=1;for(int j=0;j<p.shared;j++)Q*=p.q;
    for(int a=0;a<Q;a++){Vec x{};int z=a;for(int j=0;j<p.shared;j++){x[j]=z%p.q;z/=p.q;}write(0,x);}
    for(int r=0;r<p.n;r++)for(int z=1;z<p.P;z++)for(int a=0;a<Q;a++){
        Vec x{};int h=a;for(int j=0;j<p.shared;j++){x[j]=h%p.q;h/=p.q;}
        for(int j=0;j<p.dim;j++)x[j+p.shared]=p.tail[z][j];write(r,x);
    }
    std::ofstream sidecar(path+".matrix");sidecar<<p.t<<' '<<p.q<<' '<<p.n<<' '<<p.k<<' '<<p.shared<<'\n';
    for(int c=0;c<p.k;c++){for(int j=0;j<p.shared;j++)sidecar<<p.labels[c][j]<<' ';sidecar<<'\n';}
    for(const auto &r:M){for(int x:r)sidecar<<x<<' ';sidecar<<'\n';}
    out.close();assert(out);
}

int main(int argc,char **argv) {
    if(argc<9){std::fprintf(stderr,"Usage: %s t q n k shared seconds threads output [seed] [heads]\n",argv[0]);return 2;}
    int t=std::atoi(argv[1]),q=std::atoi(argv[2]),n=std::atoi(argv[3]),k=std::atoi(argv[4]),shared=std::atoi(argv[5]);
    double seconds=std::atof(argv[6]);int threads=std::atoi(argv[7]);uint64_t seed=argc>9?std::strtoull(argv[9],nullptr,10):20261212ULL;
    Problem p(t,q,n,k,shared,argc>10?argv[10]:"");Matrix answer,initial;
    if(argc>11 && std::string(argv[11])!="-"){
        std::ifstream in(argv[11]);int T,Q,R,K,S;in>>T>>Q>>R>>K>>S;
        assert(in && T==t && Q==q && R==n && S==shared);
        for(int c=0;c<K;c++)for(int j=0;j<shared;j++){int v;in>>v;assert(in);if(c<k)p.labels[c][j]=v;}
        initial.assign(n,std::vector<int>(std::min(K,k)));
        for(int r=0;r<n;r++)for(int c=0;c<K;c++){int v;in>>v;assert(in && v>=0 && v<p.P);if(c<k)initial[r][c]=v;}
    }
    bool solved=solve(p,seconds,threads,seed,answer,initial);
    if(!answer.empty()){
        std::ofstream st(std::string(argv[8])+".state");st<<t<<' '<<q<<' '<<n<<' '<<k<<' '<<shared<<'\n';
        for(int c=0;c<k;c++){for(int j=0;j<shared;j++)st<<p.labels[c][j]<<' ';st<<'\n';}
        for(auto &r:answer){for(int x:r)st<<x<<' ';st<<'\n';}
    }
    if(!solved)return 1;
    for(const Set&s:p.sets){bool ok=false;for(int r=0;r<n;r++)ok|=p.covers(answer,r,s);assert(ok);}
    write_array(p,answer,argv[8]);
    long long qt=1,qs=1;for(int i=0;i<t;i++)qt*=q;for(int i=0;i<shared;i++)qs*=q;
    std::printf("SAVED %s N=%lld k=%d t=%d q=%d shared_dimension=%d\n",argv[8],n*(qt-qs)+qs,k,t,q,shared);
    return 0;
}
