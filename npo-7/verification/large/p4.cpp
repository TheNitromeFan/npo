// The combinatorial search is unchanged. Use 64-bit table offsets and
// bound intermediate matrix entries before accumulating the row sums.
#include <cstddef>
#include <limits>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <cstdlib>
#include <array>
#include <vector>
#include <ctime>
#include <cstdint>
using namespace std;
using ll=long long;
static_assert(sizeof(size_t)>=8 && numeric_limits<int>::digits>=31);
using Counter=unsigned long long;
const int MAXN=22;
using Matrix=array<array<int,MAXN>,MAXN>;
int h,det[MAXN],bottom,rows[MAXN],perm[MAXN];
Matrix invs[MAXN];
Counter counts[MAXN],nodes,ndeep,nleaves;
void check(bool ok){if(!ok){cerr<<"error"<<endl;exit(2);}}
int divex(ll n,int d){check(d&&n%d==0&&abs(n/d)<10000000);return n/d;}
void init(){
 h--;
 ll A[MAXN][MAXN*2]={}; int den=1;
 for(int i=0;i<h;i++){
  for(int j=0;j<h;j++)A[i][j]=rows[i]>>j&1;
  A[i][i+h]=1;perm[i]=i;
 }
 for(int i=0;i<h;i++){
  int j=i;while(j<h&&!A[j][i])j++;
  check(j<h);
  if(i!=j)swap(A[i],A[j]);
  for(int j=0;j<h;j++)if(j!=i){
   for(int t=0;t<2*h;t++)if(t!=i)A[j][t]=divex(A[j][t]*A[i][i]-A[j][i]*A[i][t],den);
   A[j][i]=0;
  }
  den=A[i][i];
 }
 det[h]=abs(den);
 for(int i=0;i<h;i++)for(int j=0;j<h;j++)
   invs[h][i][j]=A[i][j+h]*(den>0?1:-1);
 check(det[h]>0&&det[h]<=10000);
 for(int i=0;i<h;i++)for(int j=0;j<h;j++)check(abs(invs[h][i][j])<=10000);
 int m=h++;
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){
    invs[h][i][j]=invs[m][i][j];
 }
 int v=-2*det[m];
 for(int i=0;i<m;i++){
    int t=0;for(int j=0;j<m;j++)t+=invs[m][i][j];
    invs[h][i][m]=invs[h][m][i]=-t;
    v+=t;
 }
 invs[h][m][m]=v;
 for(int i=0;i<h;i++)for(int j=0;j<h;j++)check(abs(invs[h][i][j])<=10000);
 perm[m]=m;
 det[h]=det[m];
 for(bottom=h;bottom>1;bottom--){
  int n=bottom,m=n-1;
  auto &Q=invs[n];
  int v=-1;
  for(int i=0;i<n;i++)if(Q[i][i]>0&&(v<0||Q[i][i]<Q[v][v]))v=i;
  if(v<0)break;
  if(v!=m){
   swap(perm[m],perm[v]);
   for(int t=n;t<=h;t++){
    swap(invs[t][m],invs[t][v]);
    for(int j=0;j<t;j++)swap(invs[t][j][m],invs[t][j][v]);
   }
  }
  det[m]=Q[m][m];
  for(int i=0;i<m;i++)for(int j=0;j<m;j++)invs[m][i][j]=divex(ll(Q[i][j])*det[m]-ll(Q[i][m])*Q[m][j],det[n]);
 }
 for(int t=bottom;t<=h;t++){
   check(det[t]>0 && det[t]<=10000);
   for(int i=0;i<t;i++)for(int j=0;j<t;j++)check(abs(invs[t][i][j])<=10000);
 }
 for(int i=0;i<h;i++)for(int j=0;j<h;j++){
   int w=0;
   for(int k=0;k<h;k++)w+=(1-2*((rows[perm[i]]>>perm[k])&1))*invs[h][k][j];
   check(w==(i==j?-2*det[h]:0));
 }
}

int ps[22][2][1024];
inline int prod(int t,int x,int y){
 auto p=ps[t];
 return p[0][x&1023]+p[1][x>>10]-p[0][y&1023]-p[1][y>>10];
}
void setPs(){
 for(int t=0;t<h;t++)for(int c=0;c<2;c++){
    auto p=ps[t][c];
    for(int i=1;i<1024;i++)p[i]=p[i&(i-1)]+invs[t>=bottom?t+1:bottom][t][__builtin_ctz(i)+10*c];
 }
}
int minq,threshold=2;
ll edges;
struct Edge{int x,y,r;};
vector<Edge> pairs;
void rec(int t,int x,int y,int q){
 counts[t]++;
 if(t<bottom){
  int u=prod(t,x,y);
  int w=invs[bottom][t][t];
  rec(t+1,x,y,q);
  rec(t+1,x|(1<<t),y,q+w+2*u);
  if(x)rec(t+1,x,y|(1<<t),q+w-2*u);
  return;
 }
 if(t>=bottom&&q>=-threshold*det[t])return;
 if(t==h){
  pairs.push_back({x,y,-q});minq=min(q,minq);
  edges+=1ll<<(h-__builtin_popcount(x|y));
  return;
 }
 int z=(t>=bottom?prod(t,x,y):0),w=invs[t+1][t][t];
 for(int i=x?-1:0;i<=1;i++){
    int v=0;
    if(t>=bottom){ll r=z+i*w;ll num=ll(q)*det[t+1]+r*r;if(num>=0)continue;v=divex(num,w);}
    rec(t+1,x|((i==1)<<t),y|((i==-1)<<t),v);
 }
}

const int MAXM=1<<19;
struct Adj{int m,r;};
vector<Adj> nb[MAXM];unsigned char flag[MAXM];
int hx[3][1<<8][1<<8]; // unused
int d,L,D;
ll freq[22],totalEdges;
int vals[3][3][128][128];
int norm(int x,int y){
 int sm=0;
 for(int b=0;b<3;b++)for(int c=0;c<3;c++)sm+=vals[b][c][(x>>(7*b))&127][(y>>(7*c))&127];
 return sm;
}
int dest(int x,int y){
 int r=0;
 for(int b=0;b<3;b++)for(int c=0;c<3;c++){
  int u=(x>>(7*b))&127,v=(y>>(7*c))&127;
  auto &q=vals[b][c];r+=2*q[u][v]-q[u][(x>>(7*c))&127]-q[(y>>(7*b))&127][v];
 }
 return r;
}
void initV(){
 for(int b=0;b<3;b++)for(int c=0;c<3;c++){
  auto &a=vals[b][c];
  for(int j=0;j<7;j++)for(int u=1;u<128;u++)
   a[1<<j][u]=a[1<<j][u&(u-1)]+invs[h][7*b+j][7*c+__builtin_ctz(u)];
  for(int j=1;j<128;j++)if(j&(j-1))for(int u=1;u<128;u++)
   a[j][u]=a[j&(j-1)][u]+a[j&-j][u];
 }
}

int maxsz,limit,tab[1<<20];

int allowed[1<<20],dist[22][22],active[22],valid;
int rm[22];
int need(int x){
 int c=0;
 for(int i=valid;i;i&=i-1){
    int w=__builtin_popcount(x^rm[__builtin_ctz(i)]);
    c=max(c,min(w,h-w));
 }
 return max(0,d-1-c);
}
void createMasks(){
 int tmax=h-1;
 valid=0;
 for(int k=0;k<h;k++){
  int best=d;
  rm[k]=0;
  for(int j=0;j<h;j++)rm[k]|=((rows[perm[k]]>>perm[j])&1)<<j;
  for(int i=0;i<h;i++)if(k!=i){
    int a=perm[k], b=perm[i];
    int diff=__builtin_popcount(rows[a]^rows[b]);
    if((rows[a]>>b)&1)diff=h-diff;
    dist[k][i]=diff;
    best=min(best,2*diff);
  }
  if(best>=d)valid|=1<<k;
 }
}
extern int selected[15];int roots(int t){
 int ok=valid;
 for(int j=1;j<t;j++)ok&=~(selected[j]^selected[0]);
 return ok;
}

struct Option{
 int x,edges,diag,rx;
 int off[15];
};


int strength[MAXM],hi[MAXM],wl[MAXM],ord[MAXM];
int cnt[MAXM],hist[MAXM],hits[100000];
size_t beginAt[MAXM+1];
int act[MAXM],mark[MAXM];
vector<Adj> weak;
vector<Option> tail;
vector<Edge> strong;
int X0,Y0;
int cmpr(int x){return (x<(L>>1)?x:L-1-x);}
bool smaller(int x,int y){return wl[x]<wl[y]||(wl[x]==wl[y]&&cmpr(x)<cmpr(y));}
bool strongTest(vector<Option>& opts,int dy,int both){
 check(opts.size()<100000);int n=int(opts.size());
 fill(hits,hits+n,0);
 size_t c=0;
 for(int i=0;i<n;i++){
   int p=opts[i].x;
   if(i==0||opts[i-1].x!=p){mark[p]=i+1;act[p]=0;}
 }
 for(int i=0;i<n;i++){
    auto &a=opts[i];int p=a.x;
    for(auto edge:nb[p]){
       int q=edge.m, r=edge.r, k=mark[q]-1;
       if(k<0||!(both&~(p^q)&~(p^X0)))continue;
       for(;k<n&&opts[k].x==q;k++){
          auto &b=opts[k];
          int u=a.rx+b.rx-r;check(!(u%2));
          int z=divex(ll(dy)*(u/2)-ll(a.off[1])*b.off[1],D);
          ll w=z+dy;
          if(ll(a.diag)*b.diag<=w*w)continue;
          hits[i]++;hits[k]++;c++;act[p]=act[q]=1;
       }
    }
 }
 for(auto &a:opts)mark[a.x]=0;
 if(c<2)return false;
 int last=-1,na=0,nc=0;
 tail.clear();
 for(int i=0;i<n;i++){
    auto &a=opts[i];
    if(hits[i]+__builtin_popcount(a.edges)<max(1,hi[a.x]))continue;
    if(act[a.x]){
       if(a.x!=last){last=a.x;na++;}
       opts[nc++]=a;
    }else tail.push_back(a);
 }
 if(na<4||nc+int(tail.size())<5)return false;
 opts.resize(nc);opts.insert(opts.end(),tail.begin(),tail.end());return true;
}
int deg[15],selected[15],mins[15],piv[15],cm[15],lo[22],dep;
Counter visits[15];
vector<Option> pool[15];
int cloneMask[19],activeVertices[19],gcol[15][15];
int liveRoots(int t){
    int ok=roots(t),res=0;
    while(ok){
      int k=__builtin_ctz(ok);
      bool pass=true;
      for(int i=0;i<h;i++)if(i!=k){
        int wt=0;
        for(int j=0;j<t;j++)wt+=((selected[j]>>i)^(selected[j]>>k)^(rm[k]>>i))&1;
        if(wt>dist[k][i] || t-wt>dist[k][i]){pass=false;break;}
      }
      if(pass)res|=1<<k;
      ok&=ok-1;
    }
    return res;
}

int cached=-1;
void fetchWeak(int x){
 if(cached==x)return;cached=x;weak.clear();
 for(auto a:pairs){
   int v=a.x|a.y;
   if((x&v)==a.x||(x&v)==a.y)weak.push_back({x^v,a.r});
 }
 beginAt[x]=0;cnt[x]=int(weak.size());
}
bool finish(int core, int t, size_t start, int ok){
 if(t==10)return true;
 int x=selected[0];
 for(size_t j=start;j<beginAt[x]+cnt[x];j++){
    int v=weak[j].m;
    int allowed=ok&~(x^v);
    if(!allowed)continue;
    bool good=false;
    while(allowed){
        int k=__builtin_ctz(allowed);
        int w=__builtin_popcount(v^rm[k]);
        if(w==9||w==10){good=true;break;}
        allowed&=allowed-1;
    }
    if(!good)continue;
    for(int i=0;i<t;i++){
       int w=__builtin_popcount(v^selected[i])+deg[i];
       if(w<10||w>18){good=false;break;}
    }
    if(!good)continue;
    int diag=weak[j].r, old=diag;
    for(int i=1;i<t;i++){
        int r=dest(selected[i],v);
        if(r<=0){good=false;break;}
        int z=dest(x,selected[i])-2*D*(cm[i]&1)+old-r;
        check(z%2==0);z/=2;
        for(int b=1;b<i;b++)z=divex(ll(piv[b])*z-ll(activeVertices[b])*gcol[i][b],piv[b-1]);
        ll num=ll(diag)*piv[i]-ll(z)*z;
        if(num<=0){good=false;break;}
        diag=divex(num,piv[i-1]);activeVertices[i]=z;
    }
    if(!good)continue;
    selected[t]=v;deg[t]=0;cm[t]=0;piv[t]=diag;
    for(int i=1;i<t;i++)gcol[t][i]=activeVertices[i];
    int live=liveRoots(t+1);
    if(live&&finish(core,t+1,j+1,live))return true;
 }
 return false;
}

bool extend(int t){
 dep=max(dep,t);
 auto &o=pool[t];
 check(o.size()<=256ull*100000);
 int left=d-t,sz=int(o.size());

 if(sz<7-t)return false;
 visits[t]++;
 int shortage=0;
 for(int i=0;i<t;i++){
  int deficit=max(1,mins[i])-deg[i];
  if(deficit>left)return false;
  if(deficit>0){
    shortage=1;
    for(auto &b:o)if((b.edges>>i&1)&&--deficit==0)break;
    if(deficit>0)return false;
  }
 }
 int ok=roots(t);
 if(!ok)return false;
 if(t>=5) {
    while(ok){
      int k=__builtin_ctz(ok);
      bool pass=true;
      for(int i=0;i<h;i++)if(i!=k){
        int wt=0;
        for(int j=0;j<t;j++)wt+=((selected[j]>>i)^(selected[j]>>k)^(rm[k]>>i))&1;
        if(wt>dist[k][i] || t-wt>dist[k][i]){pass=false;break;}
      }
      if(pass)break;
      ok&=ok-1;
    }
    if(!ok)return false;
 }

 if(t>=7&&!shortage){
   // positive inertia of F on nonisolates >=4, here just edge-count test
   int edges=0;for(int j=0;j<t;j++)edges+=deg[j];if(edges>=8){int live=liveRoots(t); if(live)fetchWeak(selected[0]); if(live&&finish(t,t,beginAt[selected[0]],live))return true;}
 }
 if(left==0)return false;
 int req=max(1,7-t);
 auto &next=pool[t+1];
 for(int i=0;i<=sz-req;i++){
  auto &a=o[i];int j=i+1;
  if(t<=5&&!act[a.x])break;
  if(!(ok&~(a.x^selected[0])))continue;
  if(__builtin_popcount(a.edges)+left-1<hi[a.x])continue;
  while(j<sz&&o[j].x==a.x)j++;
  if(sz-j<req-1)continue;
  next.clear();
  for(;j<sz;j++){
   auto &b=o[j];
   if(!(ok&~(a.x^selected[0])&~(a.x^b.x)))continue;
   int r=dest(a.x,b.x);
   if(r<=0)continue;
   int u=a.rx+b.rx-r;
   check(u%2==0);
   int z=u/2;
   for(int k=1;k<t;k++)z=divex(ll(piv[k])*z-ll(a.off[k])*b.off[k],piv[k-1]);
   for(int e=0;e<2&&r>2*D*e;e++){
    int len=__builtin_popcount(a.x^b.x)+__builtin_popcount(a.edges^b.edges);
    if(e?(len>h-1||len+left<12):(len+left-2<d||len>18))continue;
    ll w=z+e*piv[t-1];
    ll num=ll(a.diag)*b.diag-w*w;
    if(num<=0)continue;
    Option c=b;c.edges|=e<<t;c.off[t]=w;c.diag=divex(num,piv[t-1]);next.push_back(c);
   }
  }
  if(int(next.size())<req-1)continue;
  for(int i=1;i<t;i++)gcol[t][i]=a.off[i];
  deg[t]=__builtin_popcount(a.edges);selected[t]=a.x;mins[t]=max(hi[a.x],1);piv[t]=a.diag;cm[t]=a.edges;
  for(int k=0;k<t;k++)deg[k]+=a.edges>>k&1;
  if(extend(t+1))return true;
  for(int k=0;k<t;k++)deg[k]-=a.edges>>k&1;
 }
 return false;
}


// Signed automorphisms of W can be applied to all masks at once.
// The search for automorphisms is capped. Any subset suffices for
// pruning. Each operation used is checked explicitly.
struct Sym {int maps[2][1024],sw;};
vector<Sym> syms;
int col[20],im[20],signs[20],ticks;
int edgebit(int i,int j){return rm[i]>>j&1;}
void aut(int t,int used){
 if(++ticks>30000||syms.size()>=120)return;
 if(t==h){
    int sw=0;
    for(int i=0;i<h;i++){
       for(int j=0;j<h;j++)check((edgebit(i,j)^edgebit(im[i],im[j]))==(signs[i]^signs[j]));
       sw|=signs[i]<<im[i];
    }
    Sym a;a.sw=sw;
    for(int k=0;k<2;k++){
       a.maps[k][0]=0;
       for(int x=1;x<1024;x++)a.maps[k][x]=a.maps[k][x&(x-1)]|((k*10+__builtin_ctz(x)<h?1<<im[k*10+__builtin_ctz(x)]:0));
    }
    syms.push_back(a);return;
 }
 for(int i=0;i<h;i++)if(!(used&(1<<i))&&col[i]==col[t]){
    im[t]=i;signs[t]=t==0?0:edgebit(0,t)^edgebit(im[0],i);
    bool ok=true;
    for(int j=0;j<t;j++)if(dist[t][j]!=dist[i][im[j]] || (edgebit(t,j)^edgebit(i,im[j]))!=(signs[t]^signs[j])){ok=false;break;}
    if(ok)aut(t+1,used|(1<<i));
 }
}
void getSym(){
 syms.clear();ticks=0;
 for(int i=0;i<h;i++){
   col[i]=0;for(int j=0;j<h;j++)if(i!=j)col[i]+=dist[i][j]*dist[i][j];
 }
 aut(0,0);
}

bool canonical(int x,int y){
 for(auto &a:syms){
   int p=a.sw^a.maps[0][x&1023]^a.maps[1][x>>10];
   int q=a.sw^a.maps[0][y&1023]^a.maps[1][y>>10];
   if(p>=L/2)p^=L-1,q^=L-1;
   if(p<x || (p==x&&q<y))return false;
 }
 return true;
}
Counter stage[9];
using Word=uint64_t;
struct BitTable{
 vector<Word> a,zeros;
 int nw;
 int code[4][32][32];
 Word* bits(int b,int c){return &a[size_t(243*b+c)*nw];}
 void set(){
    nw=(pairs.size()+63)/64;
    check(nw>0);a.resize(size_t(972)*nw);
    zeros.resize(size_t(20)*nw);
    for(int b=0;b<4;b++){
       for(int p=0;p<32;p++)for(int q=0;q<32;q++){
          int r=0;
          for(int j=4;j>=0;j--)r=3*r+((p>>j)&1)+2*((q>>j)&1);
          code[b][p][q]=r;
       }
       fill(bits(b,0),bits(b,0)+nw,~Word(0));
       if(pairs.size()%64)bits(b,0)[nw-1]=(Word(1)<<(pairs.size()%64))-1;
       for(int w=0;w<nw;w++){
          Word pp[5]={},mm[5]={};
          int end=min((int)pairs.size()-64*w,64);
          for(int i=0;i<end;i++){
            auto v=pairs[64*w+i];
            int p=(v.x>>(5*b))&31,q=(v.y>>(5*b))&31;
            while(p){pp[__builtin_ctz(p)]|=Word(1)<<i;p&=p-1;}
            while(q){mm[__builtin_ctz(q)]|=Word(1)<<i;q&=q-1;}
          }
          int u=1;
          for(int j=0;j<5;j++){
             zeros[(5*b+j)*size_t(nw)+w]=~(mm[j]|pp[j]);bits(b,u)[w]=~mm[j]&bits(b,0)[w];bits(b,2*u)[w]=~pp[j]&bits(b,0)[w];u*=3;
          }
       }
       for(int u=1;u<243;u*=3)for(int k=1;k<3;k++){
          Word *c=bits(b,k*u);
          for(int r=1;r<u;r++){
             Word *p=bits(b,k*u+r),*q=bits(b,r);
             for(int w=0;w<nw;w++)p[w]=q[w]&c[w];
          }
       }
    }
 }
 Word *get(int b, int x,int y){
   return bits(b,code[b][(x>>(5*b))&31][(y>>(5*b))&31]);
 }
} bt;
vector<Option> bucket[MAXM];
int mode[MAXM];
bool ternary(){
 cached=-1;
 bt.set();
 for(auto v:pairs)if(v.r>2*D){
    int bits=v.x|v.y;
    int other=L-1-bits;
    if(!(other&valid))continue;
    int lit=bits&-bits;
    Word *az=&bt.zeros[size_t(__builtin_ctz(lit))*bt.nw];
    int count=0;
    for(int f=other>>0;f;f=(f-1)&other){
       if(!(f&(other&-other)))continue;
       int x=v.x|f,y=v.y|f;
       if(strength[x]<hi[x]||strength[y]<hi[y])continue;
       if(smaller(y,x))swap(x,y);
       if(x>=L/2)x^=L-1,y^=L-1;
       if(!canonical(x,y))continue;
       mode[f]=1;count++;bucket[f].clear();
    }
    if(!count)continue;
    stage[2]+=count;
    int dy=v.r-2*D;
    // v^T M times a binary vector, stored in 4 blocks of 5.
    int tabV[4][32]={};
    for(int i=0;i<h;i++){
        int u=0;
        for(int j=v.x;j;j&=j-1)u+=invs[h][i][__builtin_ctz(j)];
        for(int j=v.y;j;j&=j-1)u-=invs[h][i][__builtin_ctz(j)];
        tabV[i/5][1<<(i%5)]=2*u;
    }
    for(int b=0;b<4;b++)for(int j=2;j<32;j++)if(j&(j-1))
        tabV[b][j]=tabV[b][j&(j-1)]+tabV[b][j&-j];
    auto dotV=[&](int p){return tabV[0][p&31]+tabV[1][(p>>5)&31]+tabV[2][(p>>10)&31]+tabV[3][p>>15];};
    for(int sign=0;sign<2;sign++){
       int up=sign?v.y:v.x,un=sign?v.x:v.y;
       Word *a0=bt.get(0,up,un),*a1=bt.get(1,up,un),*a2=bt.get(2,up,un),*a3=bt.get(3,up,un);
       for(int w=0;w<bt.nw;w++){
          Word word=az[w]&a0[w]&a1[w]&a2[w]&a3[w];
          while(word){
             auto u=pairs[64*w+__builtin_ctzll(word)];word&=word-1;
             int p=sign?u.y:u.x,q=sign?u.x:u.y;
             
             int common=other&~(p|q);
             if(!(common&valid))continue;
             int x=v.x|(p&other),y=v.y|(p&other),z=x^p^q;
             int r=v.r+u.r+dotV(p)-dotV(q);
             if(r<=0)continue;
             stage[3]++;
             for(int ax=0;ax<2&&u.r>2*D*ax;ax++)for(int ay=0;ay<2&&r>2*D*ay;ay++){
                int dz=u.r-2*D*ax,yz=r-2*D*ay;
                int cross=(dy+dz-yz)/2;check(2*cross==dy+dz-yz);
                ll num=ll(dy)*dz-ll(cross)*cross;
                if(num<=0)continue;
                int diag=divex(num,D);
                for(int f=common;;f=(f-1)&common){
                   int m=(x|f)&other;
                   bool flip=!(m&(other&-other));
                   if(flip)m^=other;
                   int k=(z|f)^(flip?L-1:0);
                   if(mode[m]&&strength[k]&&strength[k]>=hi[k]){
                      int a=v.x|m,b=v.y|m;
                      bool sw=smaller(b,a);int mn=sw?b:a;
                      if(!smaller(k,mn)){
                        int opp=sw?a:b;
                        bool adj=(sw^flip)?ay:ax;
                        if(!adj || ((k^(mn>=L/2?L-1:0))>=(opp^(mn>=L/2?L-1:0)))){
                           Option t{k,flip?ay+2*ax:ax+2*ay,diag,flip?yz:dz,{}};
                           t.off[1]=flip?dy-cross:cross;
                           bucket[m].push_back(t);
                        }
                      }
                   }
                   if(!f)break;
                }
             }
          }
       }
    }
    for(int m=other;m;m=(m-1)&other)if(mode[m]){
       mode[m]=0;
       auto &opts=pool[2];opts.swap(bucket[m]);
       maxsz=max(maxsz,int(opts.size()));
       if(int(opts.size())<5)continue;
       stage[4]+=opts.size();
       int x=v.x|m,y=v.y|m;
       X0=x;Y0=y;
       sort(opts.begin(),opts.end(),[](const Option &a,const Option &b){return a.x<b.x;});if(!strongTest(opts,dy,valid&other))continue;
       stage[5]+=opts.size();
       selected[0]=x;selected[1]=y;cm[1]=1;deg[0]=deg[1]=1;mins[0]=hi[x];mins[1]=hi[y];piv[0]=D;piv[1]=dy;
       if(extend(2))return true;
    }
 }
 return false;
}


bool ext(){
 init();D=det[h];setPs();createMasks();if(!valid)return false;
 edges=minq=0;pairs.clear();threshold=0;rec(0,0,0,0);
 vector<int> xs;
 getSym();
 strong.clear();
 for(auto a:pairs)if(a.r>2*D){
   int mask=L-1-a.x-a.y;if(!(mask&valid))continue;
   for(int z=mask;;z=(z-1)&mask){
    int p=a.x|z,q=a.y|z;
    if(!strength[p]++)xs.push_back(p);
    if(!strength[q]++)xs.push_back(q);
    strong.push_back({p,q,a.r});
    if(!z)break;
   }
 }
 stage[0]+=strong.size();
 if(strong.empty())return false;
 for(int x:xs){hi[x]=need(x);wl[x]=strength[x];}
 for(auto a:strong){
    int p=a.x,q=a.y;
    if(strength[p]<hi[p]||strength[q]<hi[q])continue;
    if(strength[p]>strength[q])swap(p,q);
    nb[p].push_back({q,a.r});
 }
 initV();

 // main loop
 bool success=ternary();
 if(success)fill(mode,mode+L,0);
 for(int x:xs){cnt[x]=0;strength[x]=0;ord[x]=-1;flag[x]=0;nb[x].clear();}

 return success;
}
int main(int argc,char**argv){
 check(argc>=4);h=atoi(argv[1]);check(h==19);L=1<<h;
 ifstream f(argv[2]);int j=0,yes=0;
 d=atoi(argv[3]);
 check(argc>=4&&(h==19)&&d==29-h&&bool(f));
 while(f>>rows[0]){
  for(int i=1;i<h-1;i++)check(bool(f>>rows[i]));
  for(int i=0;i<h-1;i++){
    check(0<=rows[i] && rows[i]<(1<<(h-1)) && !(rows[i]>>i&1));
    for(int k=0;k<i;k++)check(((rows[i]>>k)^(rows[k]>>i))%2==0);
  }
  maxsz=0;dep=0;fill(stage,stage+9,0);
  if(argc>=5&&j<atoi(argv[4])){j++;continue;}
  if(argc>=6&&j>=atoi(argv[5]))break;
  double old=clock()*.001;if(ext()){yes++;cout<<"SURVIVOR "<<j<<" "<<maxsz<<" "<<edges<<" "<<pairs.size()<<" "<<det[h]<<endl;exit(1);}
  if(clock()*.001-old>3)cerr<<"slow "<<j<<" at "<<clock()*.001<<" sec, dep "<<dep<<" max pool "<<maxsz<<" bottom "<<bottom<<" pairs "<<pairs.size()<<endl;freq[dep]++;for(int x=0;x<6;x++)cerr<<stage[x]<<" ";
  j++;
  if(true)cerr<<j<<" with candidates "<<yes<<" t "<<clock()*.001<<endl;
 }
 cerr<<"done "<<j<<" with candidates "<<yes<<" t "<<clock()*.001<<" profile";
 for(int i=0;i<22;i++)cerr<<" "<<freq[i];cerr<<endl;
}


