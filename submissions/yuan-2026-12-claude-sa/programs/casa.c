// casa.c — SA for covering arrays with optional base array and column extension.
// usage: casa t v k N basefile|- fixbase(0/1) seed seconds outprefix [T0 Tmin alpha cand]
// Rows: first min(N, N0) rows from base (columns >= k0 random), rest random.
// fixbase=1: base cells in base columns are frozen; only t-sets touching a new column are tracked.
// Whenever cost hits 0 writes outprefix_N.txt, then deletes a row and continues with N-1.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

static uint64_t rs;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urnd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+ts.tv_nsec*1e-9; }

int t,v,k,N,N0=0,k0=0,fixbase,vt;
uint8_t *A; // N x k (allocated with capacity)
int cap;
int nsets; int *scol; // nsets*t
int *clist_start,*clist; // per column list of (set*8+pos)
uint8_t *cnt; uint32_t *unc; int32_t *upos; long nunc;
int pw[16]; uint8_t *Abest; long bestEver;

static inline int isfree(int r,int c){ return !fixbase || r>=N0 || c>=k0; }
static inline void addunc(uint32_t p){ upos[p]=nunc; unc[nunc++]=p; }
static inline void delunc(uint32_t p){ long i=upos[p]; uint32_t q=unc[--nunc]; unc[i]=q; upos[q]=i; upos[p]=-1; }
static inline int setidx(int s,int r){ int idx=0; const int*c=scol+s*t; for(int i=0;i<t;i++) idx+=A[r*k+c[i]]*pw[i]; return idx; }

static void rowadd(int r,int sign){
  for(int s=0;s<nsets;s++){ uint32_t p=(uint32_t)s*vt+setidx(s,r);
    if(sign>0){ if(cnt[p]==0) delunc(p); if(cnt[p]<255) cnt[p]++; } else { cnt[p]--; if(cnt[p]==0) addunc(p);} }
}
static int delta(int r,int c,int b){ int a=A[r*k+c]; if(a==b) return 0; int d=0;
  for(int j=clist_start[c];j<clist_start[c+1];j++){ int s=clist[j]>>4,pos=clist[j]&15;
    int idx=setidx(s,r); uint32_t po=(uint32_t)s*vt+idx, pn=po+(b-a)*pw[pos];
    if(cnt[po]==1) d++; if(cnt[pn]==0) d--; }
  return d; }
static void apply(int r,int c,int b){ int a=A[r*k+c]; if(a==b) return;
  for(int j=clist_start[c];j<clist_start[c+1];j++){ int s=clist[j]>>4,pos=clist[j]&15;
    int idx=setidx(s,r); uint32_t po=(uint32_t)s*vt+idx, pn=po+(b-a)*pw[pos];
    cnt[po]--; if(cnt[po]==0) addunc(po); if(cnt[pn]==0) delunc(pn); if(cnt[pn]<255) cnt[pn]++; }
  A[r*k+c]=b; }

static void rebuild(){ size_t np=(size_t)nsets*vt; memset(cnt,0,np); nunc=0; for(size_t p=0;p<np;p++){ upos[p]=nunc; unc[nunc++]=(uint32_t)p; } for(int r=0;r<N;r++) rowadd(r,1); }
static void save(const char*pre){ char fn[512]; sprintf(fn,"%s_%d.txt",pre,N); char tmp[520]; sprintf(tmp,"%s.tmp",fn);
  FILE*f=fopen(tmp,"w"); for(int r=0;r<N;r++){ for(int c=0;c<k;c++) fputc('0'+A[r*k+c],f); fputc('\n',f);} fclose(f); rename(tmp,fn);
  fprintf(stderr,"SAVED %s\n",fn); fflush(stderr); }

int main(int argc,char**argv){
  if(argc<10){fprintf(stderr,"usage\n");return 1;}
  t=atoi(argv[1]);v=atoi(argv[2]);k=atoi(argv[3]);N=atoi(argv[4]);const char*bf=argv[5];fixbase=atoi(argv[6]);
  rs=strtoull(argv[7],0,10)*2654435761ULL+88172645463325252ULL; double secs=atof(argv[8]); const char*pre=argv[9];
  double T0=argc>10?atof(argv[10]):1.0, Tmin=argc>11?atof(argv[11]):0.05, alpha=argc>12?atof(argv[12]):0.99999; int cand=argc>13?atoi(argv[13]):1;
  int stopN=argc>14?atoi(argv[14]):0; double pmove=argc>15?atof(argv[15]):0.5; double pg=argc>18?atof(argv[18]):0; int restore=argc>19?atoi(argv[19]):0;
  vt=1; for(int i=0;i<t;i++){pw[i]=vt; vt*=v;}
  cap=N+10; A=calloc((size_t)cap*k,1);
  for(int i=0;i<cap*k;i++) A[i]=rnd()%v;
  if(strcmp(bf,"-")){ FILE*f=fopen(bf,"r"); char line[100000]; int r=0;
    while(fgets(line,sizeof line,f)){ if(line[0]=='#') continue; int c=0; char*p=line;
      // accept digit strings or whitespace separated
      int toks=0; for(char*q=line;*q;q++) if(*q==' '||*q=='\t') toks++;
      if(toks==0){ for(;*p&&*p!='\n'&&*p!='\r';p++){ if(*p>='0'&&*p<='9'){ if(r<N&&c<k) A[r*k+c]=*p-'0'; c++;} else if(*p=='*'){ if(r<N&&c<k) A[r*k+c]=rnd()%v; c++;} } }
      else { char*save_; for(char*tok=strtok_r(line," \t\r\n",&save_);tok;tok=strtok_r(0," \t\r\n",&save_)){ int x=(tok[0]=='*')?(int)(rnd()%v):atoi(tok); if(r<N&&c<k) A[r*k+c]=x; c++; } }
      if(c==0) continue; if(!k0) k0=c; r++; }
    fclose(f); N0=r<N?r:N; if(k0>k) k0=k; if(argc>16&&atoi(argv[16])>0) k0=atoi(argv[16]); if(argc>17&&atoi(argv[17])>0&&atoi(argv[17])<N0) N0=atoi(argv[17]); fprintf(stderr,"base %d x %d\n",r,k0);
  } else { fixbase=0; }
  // sets
  int *cur=malloc(t*sizeof(int)); long cap_s=1000000; scol=malloc(cap_s*t*sizeof(int)); nsets=0;
  for(int i=0;i<t;i++) cur[i]=i;
  while(1){ int track = !fixbase || cur[t-1]>=k0; // cur sorted, max is last
    if(track){ if(nsets>=cap_s){cap_s*=2; scol=realloc(scol,cap_s*t*sizeof(int));} memcpy(scol+(long)nsets*t,cur,t*sizeof(int)); nsets++; }
    int i=t-1; while(i>=0 && cur[i]==k-t+i) i--; if(i<0) break; cur[i]++; for(int j=i+1;j<t;j++) cur[j]=cur[j-1]+1; }
  clist_start=calloc(k+1,sizeof(int)); for(long s=0;s<nsets;s++) for(int i=0;i<t;i++) clist_start[scol[s*t+i]+1]++;
  for(int c=0;c<k;c++) clist_start[c+1]+=clist_start[c];
  clist=malloc((size_t)clist_start[k]*sizeof(int)); int*fill=calloc(k,sizeof(int));
  for(long s=0;s<nsets;s++) for(int i=0;i<t;i++){ int c=scol[s*t+i]; clist[clist_start[c]+fill[c]++]=(int)(s<<4|i); }
  size_t np=(size_t)nsets*vt; fprintf(stderr,"t=%d v=%d k=%d N=%d N0=%d k0=%d fix=%d sets=%d pairs=%zu\n",t,v,k,N,N0,k0,fixbase,nsets,np);
  cnt=calloc(np,1); unc=malloc(np*4); upos=malloc(np*4); nunc=0;
  for(size_t p=0;p<np;p++){ upos[p]=nunc; unc[nunc++]=(uint32_t)p; }
  for(int r=0;r<N;r++) rowadd(r,1);
  fprintf(stderr,"init uncovered %ld\n",nunc); Abest=malloc((size_t)cap*k); memcpy(Abest,A,(size_t)N*k); bestEver=nunc;
  double t0=now(), T=T0, tcyc=t0; long it=0; long best=nunc; double lastrep=t0;
  while(1){
    if(nunc==0){ save(pre); if(N-1<=stopN) break;
      // remove row with fewest unique coverings among removable rows
      int lo=fixbase?N0:0; if(lo>=N){ fprintf(stderr,"no removable rows\n"); break; }
      int *uniq=calloc(N,sizeof(int));
      for(int s=0;s<nsets;s++) for(int r=lo;r<N;r++){ uint32_t p=(uint32_t)s*vt+setidx(s,r); if(cnt[p]==1) uniq[r]++; }
      int br=lo; for(int r=lo;r<N;r++) if(uniq[r]<uniq[br]) br=r;
      rowadd(br,-1); if(br!=N-1) memcpy(A+br*k,A+(N-1)*k,k); N--; free(uniq);
      fprintf(stderr,"[%.0fs] N->%d uncovered %ld\n",now()-t0,N,nunc); best=nunc; T=T0; tcyc=now(); bestEver=nunc; memcpy(Abest,A,(size_t)N*k); continue; }
    // move: pick uncovered tuple; choose a row at min hamming distance (respecting frozen cells), set its cells
    uint32_t p=unc[rnd()%nunc]; int s=p/vt, idx=p%vt; const int*sc=scol+s*t; int tv[16]; for(int i=0;i<t;i++) tv[i]=(idx/pw[i])%v;
    if(pg>0 && urnd()<pg){
      int bestd=1<<30,nb=0,br=-1,bc=-1,bb=-1;
      for(int r=0;r<N;r++){ int d=0,mc=-1,mp=0; const uint8_t*row=A+r*k;
        for(int i=0;i<t;i++) if(row[sc[i]]!=tv[i]){ if(!isfree(r,sc[i])||++d>1) {d=9;break;} mc=sc[i]; mp=i; }
        if(d!=1) continue;
        int dd=delta(r,mc,tv[mp]);
        if(dd<bestd){bestd=dd;nb=1;br=r;bc=mc;bb=tv[mp];} else if(dd==bestd){ nb++; if(rnd()%nb==0){br=r;bc=mc;bb=tv[mp];} } }
      if(br>=0 && (bestd<=0 || urnd()<exp(-bestd/T))) apply(br,bc,bb);
    } else
    if(urnd()<pmove){
      int bestd=99,nb=0,pick=-1;
      for(int r=0;r<N;r++){ int d=0; const uint8_t*row=A+r*k;
        for(int i=0;i<t;i++) if(row[sc[i]]!=tv[i]){ if(!isfree(r,sc[i])){d=99;break;} d++; }
        if(d<bestd){bestd=d;nb=1;pick=r;} else if(d==bestd && d<99){ nb++; if(rnd()%nb==0) pick=r; } }
      if(pick<0||bestd==0||bestd==99) continue;
      long before=nunc; int oldv[16];
      for(int i=0;i<t;i++){ oldv[i]=A[pick*k+sc[i]]; apply(pick,sc[i],tv[i]); }
      long d=nunc-before;
      if(!(d<=0 || urnd()<exp(-d/T))) for(int i=t-1;i>=0;i--) apply(pick,sc[i],oldv[i]);
    } else {
    int bestd=1<<30,br=-1,bc=-1,bb=-1;
    for(int ci=0;ci<cand;ci++){
      int r,c,tries=0; do{ r=rnd()%N; int pos=rnd()%t; c=sc[pos]; int b=tv[pos];
        if(isfree(r,c)&&A[r*k+c]!=b){ int d=delta(r,c,b); if(d<bestd){bestd=d;br=r;bc=c;bb=b;} break; } } while(++tries<50);
    }
    if(br<0) continue;
    if(bestd<=0 || urnd()<exp(-bestd/T)) apply(br,bc,bb);
    }
    it++;
    if((it&63)==0){ if(alpha>1){ double fr=fmod(now()-tcyc,alpha)/alpha; T=T0*pow(Tmin/T0,fr);} else { T*=pow(alpha,64); if(T<Tmin){ T=T0; if(restore && nunc>bestEver){ memcpy(A,Abest,(size_t)N*k); rebuild(); } } } if(nunc<bestEver){ bestEver=nunc; memcpy(Abest,A,(size_t)N*k);} }
    if((it&1023)==0){
      if(nunc<best) best=nunc;
      double tn=now(); if(tn-lastrep>30){ lastrep=tn; fprintf(stderr,"[%.0fs] N=%d unc=%ld best=%ld T=%.3f it=%ld\n",tn-t0,N,nunc,best,T,it); fflush(stderr);}
      if(tn-t0>secs) break; }
  }
  fprintf(stderr,"done N=%d unc=%ld\n",N,nunc); return 0;
}
