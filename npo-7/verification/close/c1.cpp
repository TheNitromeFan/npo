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
const int MAXN=22;
using Matrix=array<array<int,MAXN>,MAXN>;
int h,det[MAXN],bottom,rows[MAXN],perm[MAXN];
Matrix invs[MAXN];
ll counts[MAXN],nodes,ndeep,nleaves;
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

const int MAXM=1<<21;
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

struct Strong {int x,r,next;};
vector<Strong> str;
int head[1<<20],address[1<<20];
bool activeMask[1<<20];
vector<int> hits;
vector<Option> tail;
// Initially the two endpoints of a maximum-r edge have been chosen.
// Mark every remaining option that can still belong to another edge.
// Check the relevant 3 by 3 minors. Move groups with possible edges
// before the others, keeping every option within a group together.
bool strongTest(vector<Option>& opts,int dy,int both){
 int n=opts.size();
 hits.assign(n,0);
 int cnt=0;
 for(int i=0;i<n;i++){
    int p=opts[i].x;
    if(i==0||opts[i-1].x!=p){
       address[p]=i+1;
       activeMask[p]=false;
    }
 }
 for(int i=0;i<n;i++){
    auto &a=opts[i];int p=a.x;
    for(int j=head[p];j;j=str[j].next){
       auto &edge=str[j];
       int q=edge.x, r=edge.r, k=address[q]-1;
       if(k<0||r>limit||!(both&~(p^q)&~(p^selected[0])))continue;
       for(;k<n&&opts[k].x==q;k++){
          auto &b=opts[k];
          int u=a.rx+b.rx-r;check(!(u%2));
          int z=divex(ll(dy)*(u/2)-ll(a.off[1])*b.off[1],D);
          ll w=z+dy;
          if(ll(a.diag)*b.diag<=w*w)continue;
          hits[i]++;hits[k]++;cnt++;activeMask[p]=activeMask[q]=true;
       }
    }
 }
 for(auto &a:opts)address[a.x]=0;
 if(cnt<d-8)return false;
 int last=-1,act=0,na=0;
 tail.clear();
 for(int i=0;i<n;i++){
    auto &a=opts[i];
    if(hits[i]+__builtin_popcount(a.edges)<need(a.x))continue;
    if(activeMask[a.x]){
       if(a.x!=last){last=a.x;na++;}
       opts[act++]=a;
    }else tail.push_back(a);
 }
 // 8 remaining vertices, of which at most 6 can be independent.
 // If only two are incident with edges, at most one edge is possible.
 if(na<d-7||act+int(tail.size())<d-2)return false;
 opts.resize(act);opts.insert(opts.end(),tail.begin(),tail.end());return true;
}
int deg[15],selected[15],mins[15],piv[15],cm[15],lo[22],hi[22],dep;
long long visits[15];
vector<Option> pool[15];
bool extend(int t){
 dep=max(dep,t);
 auto &o=pool[t];
 int left=d-t,sz=o.size();
 if(sz<left)return false;
 visits[t]++;
 for(int i=0;i<t;i++){
  int deficit=mins[i]-deg[i];
  if(deficit>left)return false;
  if(deficit>0){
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
 if(left==0){
    int adj[10]={};
    adj[0]=2;adj[1]=1;
    for(int j=2;j<t;j++)for(int i=0;i<j;i++)if(cm[j]>>i&1)adj[i]|=1<<j,adj[j]|=1<<i;
    for(int i=0;i<t;i++)for(int j=0;j<i;j++){
        int w=__builtin_popcount(selected[i]^selected[j])+__builtin_popcount(adj[i]^adj[j]);
        if(adj[i]>>j&1)w=30-w;
        if(w<d||w>20)return false;
    }
    while(ok){
       int k=__builtin_ctz(ok);ok&=ok-1;
       bool good=true;
       int bits[21]={};
       for(int j=0;j<t;j++)for(int i=0;i<h;i++)bits[i]|=(((selected[j]>>i)^(selected[j]>>k)^(rm[k]>>i))&1)<<j;
       for(int i=0;i<h&&good;i++){
          if(i==k)continue;
          int wt=__builtin_popcount(bits[i]);
          if(wt>dist[k][i]||t-wt>dist[k][i]){good=false;break;}
          for(int j=0;j<i;j++)if(j!=k){
             int e=((rm[i]>>j)^(rm[k]>>i)^(rm[k]>>j))&1;
             int a=__builtin_popcount(bits[i]^bits[j]);
             int w=dist[i][j]+e+(e?t-a:a);
             if(w<d||w>20){good=false;break;}
          }
       }
       if(good){
          cout<<"apex "<<k<<" perm";for(int i=0;i<h;i++)cout<<" "<<perm[i];cout<<" C";for(int i=0;i<t;i++)cout<<" "<<selected[i]<<"-"<<adj[i];cout<<endl;
          return true;
       }
    }
    return false;
 }
 auto &next=pool[t+1];
 for(int i=0;i<=sz-left;i++){
  auto &a=o[i];int j=i+1;
  if(t<=d-6&&!activeMask[a.x])break;
  if(!(ok&~(a.x^selected[0])))continue;
  if(__builtin_popcount(a.edges)+left-1<need(a.x))continue;
  while(j<sz&&o[j].x==a.x)j++;
  if(sz-j<left-1)continue;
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
    if(e?(r>limit||len>h-1):(len+left-2<d))continue;
    ll w=z+e*piv[t-1];
    ll num=ll(a.diag)*b.diag-w*w;
    if(num<=0)continue;
    Option c=b;c.edges|=e<<t;c.off[t]=w;c.diag=divex(num,piv[t-1]);next.push_back(c);
   }
  }
  if(int(next.size())<left-1)continue;
  deg[t]=__builtin_popcount(a.edges);selected[t]=a.x;mins[t]=need(a.x);piv[t]=a.diag;cm[t]=a.edges;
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
   int diff=p^q,common=L-1-diff;
   if((p&common)<(common^(p&common)))p^=L-1,q^=L-1;
   if(!(p&(diff&-diff)))swap(p,q);
   if(p<x || (p==x&&q<y))return false;
 }
 return true;
}
bool ext(){
 init();D=det[h];setPs();createMasks();if(!valid)return false;
 edges=minq=0;pairs.clear();threshold=0;rec(0,0,0,0);
 vector<int> xs;
 getSym(); ll ee=0;
 str.clear();str.push_back({0,0,0});
 for(auto a:pairs)if(a.r>2*D){
   int mask=L-1-a.x-a.y;if(!(mask&valid))continue;
   for(int z=mask;;z=(z-1)&mask){
    int p=a.x|z,q=a.y|z;
    str.push_back({q,a.r,head[p]});head[p]=str.size()-1;
    if(z<(mask^z)){if(!z)break;continue;}
    if(!canonical(p,q))continue;
    int v=a.x|z; // positive side is fixed by first differing coordinate
    if(!flag[v])xs.push_back(v),flag[v]=1;
    int u=a.y|z; if(!flag[u])xs.push_back(u),flag[u]=1;
    ee++;
    if(!z)break;
   }
 }
 if(ee==0){for(auto &a:str)head[a.x]=0;fill(head,head+L,0);for(int x:xs)flag[x]=0;return false;}
 totalEdges+=ee;
 initV(); if(ee>100000)cerr<<"large "<<ee<<" autos "<<syms.size()<<" weak "<<edges<<endl;
 for(auto a:pairs){
   int mask=L-1-a.x-a.y;if(!(mask&valid))continue;
   for(int z=mask;;z=(z-1)&mask){
     int x=a.x|z,y=a.y|z;
     if(flag[x])nb[x].push_back({y,a.r});
     if(flag[y])nb[y].push_back({x,a.r});
     if(!z)break;
   }
 }

 for(int i=0;i<h;i++){
  int k=__builtin_popcount(rows[perm[i]]);
  lo[i]=d-k;hi[i]=k;
 }
 bool success=false;
 for(int x:xs){
   auto &a=nb[x];int m=a.size();
   if(m<d-1)continue;
   int nedge=0;
   for(auto v:a)nedge+=v.r>2*D;
   if(nedge<need(x))continue;
   for(auto v:a)tab[v.m]=v.r;
   for(auto v:a){
     int y=v.m;
     if(v.r<=2*D || !((x&((x^y)&-(x^y)))))continue;
     if(__builtin_popcount(x^y)>h-1)continue;
     int cmask=L-1-(x^y);
     if((x&cmask)<((cmask^x)&cmask))continue;
     if(!canonical(x,y))continue;
     limit=v.r;int dy=v.r-2*D;
     auto &opts=pool[2];opts.clear();
     for(auto w:nb[y]){
       Adj u{w.m,tab[w.m]};
       if(!u.r)continue;
       int r=w.r;
       if(r<=0 || !(valid&~(x^y)&~(x^u.m)))continue;
       for(int ax=0;ax<2&&u.r>2*D*ax;ax++)for(int ay=0;ay<2&&r>2*D*ay;ay++){
          if((ax&&u.r>limit)||(ay&&r>limit))continue;
          int dz=u.r-2*D*ax,yz=r-2*D*ay;
          ll cross=(dy+dz-yz)/2;
          check(dy+dz-yz==2*cross);
          ll num=ll(dy)*dz-cross*cross;
          if(num<=0)continue;
          Option b{u.m,ax+2*ay,divex(num,D),dz,{}};
          b.off[1]=cross;opts.push_back(b);
       }
     }
     maxsz=max(maxsz,int(opts.size()));
     if(int(opts.size())<d-2)continue;
     selected[0]=x;
     if(!strongTest(opts,dy,valid&~(x^y)))continue;
     selected[0]=x;selected[1]=y;deg[0]=deg[1]=1;mins[0]=need(x);mins[1]=need(y);piv[0]=D;piv[1]=dy;
     if(extend(2)){success=true;break;}
   }
   for(auto v:a)tab[v.m]=0;
   if(success)break;
 }
 for(int x:xs){flag[x]=0;vector<Adj>().swap(nb[x]);}
 fill(head,head+L,0);return success;
}
int main(int argc,char**argv){
 h=atoi(argv[1]);L=1<<h;
 ifstream f(argv[2]);int j=0,yes=0;
 d=atoi(argv[3]);
 check(argc>=4&&(h==20||h==19)&&d==29-h&&bool(f));
 while(f>>rows[0]){
  for(int i=1;i<h-1;i++)check(bool(f>>rows[i]));
  maxsz=0;dep=0;
  if(argc>=5&&j<atoi(argv[4])){j++;continue;}
  if(argc>=6&&j>=atoi(argv[5]))break;
  double old=clock()*.001;if(ext()){yes++;cout<<"SURVIVOR "<<j<<" "<<maxsz<<" "<<edges<<" "<<pairs.size()<<" "<<det[h]<<endl;}
  if(clock()*.001-old>1)cerr<<"slow "<<j<<" at "<<clock()*.001<<" sec, dep "<<dep<<" max pool "<<maxsz<<" bottom "<<bottom<<" pairs "<<pairs.size()<<endl;freq[dep]++;
  j++;
  if(j%20==0)cerr<<j<<" with candidates "<<yes<<" t "<<clock()*.001<<endl;
 }
 cerr<<"done "<<j<<" with candidates "<<yes<<" t "<<clock()*.001<<" profile";
 for(int i=0;i<22;i++)cerr<<" "<<freq[i];cerr<<endl;
}

