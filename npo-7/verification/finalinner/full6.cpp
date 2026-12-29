#include "../six/struct.h"
namespace low {
const int H=15, N=1<<H;
int pop(int mask){return __builtin_popcount(mask);}
int low(int mask){return __builtin_ctz(mask);}
int bit(int x,int i){return (x>>i)&1;}
// Operands of the Bareiss updates have absolute value <= 10^9.
// Thus products and differences of two products fit in signed 64 bits.
int divide(Z num, int den){
    require(den && num%den==0,"division");
    Z val=num/den;
    require(-1000000000<=val && val<=1000000000,"size");
    return int(val);
}
int h,d,L,B[H],D,M[H][H];
// Fraction-free Gauss-Jordan elimination, then explicitly check B M = D I.
void inverse(){
    int a[H][2*H]={},last=1;
    for(int i=0;i<h;i++){
        for(int j=0;j<h;j++)a[i][j]=bit(B[i],j);
        a[i][i+h]=1;
    }
    for(int i=0;i<h;i++){
        int k=i; while(k<h&&!a[k][i])++k;
        require(k<h,"singular B");
        if(k!=i)swap(a[k],a[i]);
        int p=a[i][i];
        for(int j=0;j<h;j++)if(j!=i){
            for(int t=0;t<h*2;t++)if(t!=i)
                a[j][t]=divide(Z(p)*a[j][t]-Z(a[j][i])*a[i][t],last);
            a[j][i]=0;
        }
        last=p;
    }
    D=abs(last);
    require(D<=10000,"determinant");
    for(int i=0;i<h;i++)for(int j=0;j<h;j++){
        M[i][j]=a[i][j+h]*(last<0?-1:1);
        require(abs(M[i][j])<=10000,"inverse size");
    }
    for(int i=0;i<h;i++)for(int j=0;j<h;j++){
        int aij=0;
        for(int k=0;k<h;k++)aij+=bit(B[i],k)*M[k][j];
        require(aij==(i==j?D:0),"inverse");
    }
}
// x is a column of the B by C incidence matrix. All entries in these
// quadratic forms are bounded using h<=15 and |M_ij|<=10000.
int twice[H][N],norm2[N],need[N],upper[N],code[N];
bool live[N];
int distance_num(int x,int y){ // -(x-y)^t M (x-y)
    int s=-norm2[x]-norm2[y];
    for(int m=x;m;m&=m-1)s+=twice[low(m)][y];
    return s;
}
vector<int> compatible[N];
// Enumerate ternary differences, one per pair of opposite signs.
// p and m are disjoint masks of the positive and negative coordinates.
// At a leaf all possibilities for the common 1's are restored.
void differences(int i,int p,int m,int r){
    if(i==h){
        if(r<=0||r%4||((code[p]^code[m])&0x55555555))return;
        int free=L-1-p-m;
        for(int e=free;;e=(e-1)&free){
            compatible[p|e].push_back(m|e);
            compatible[m|e].push_back(p|e);
            if(!e)break;
        }
        return;
    }
    int t=twice[i][p]-twice[i][m];
    differences(i+1,p,m,r);
    differences(i+1,p+(1<<i),m,r-M[i][i]-t);
    if(p)differences(i+1,p,m+(1<<i),r-M[i][i]+t);
}
struct Option{
    int x,edges,diag;       // edges has one bit per selected vertex of C
    int off[11];            // successive eliminated entries of the Gram matrix
};
int chosen[11],deg[11],pivot[11];
Z visits[12];

int chosenBits[11], H5;
long long leaves;
int rlo[16],rhi[16];
int threshold, initial;

long long numroots,numcross,numvalid,numhigh,tot5,totroot,totcores;
long long per[4096],csum;
map<int,int> counts;
struct Arm{
    int x[6], e[6], w[12], hard[18], m[6][12];
};
int checked(int *F,int m){
    require(m<=12,"small core size");
    long long a[18][18]={};
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)a[i][j]=bit(F[i],j);
    long long prev=1;
    for(int i=0;i<m;i++){
       int k=i;while(k<m&&!a[k][i])++k;
       if(k==m)return 0;
       if(k!=i)swap(a[k],a[i]);
       for(int j=i+1;j<m;j++)for(int k=i+1;k<m;k++)
          a[j][k]=(a[j][k]*a[i][i]-a[j][i]*a[i][k])/prev;
       prev=a[i][i];
    }
    return abs(prev);
}
int core_check(const int *g,int u){
    int use=((1<<18)-1)^(1<<u)^g[u];
    int x[12]={};
    int i=0;
    EACH(j,use){
       int a=0;
       EACH(k,use){if(bit(g[j],k))x[i]|=1<<a;++a;}
       i++;
    }
    require(i<=12,"neighbourhood core size");return checked(x,i);
}
map<int,vector<Arm>> arms;
void found(){
    leaves++;
    int g[18]={};
    for(int i=0;i<h;i++)g[i]=B[i];
    int group=0;
    for(int i=0;i<d;i++){
        int v=h+1+i;
        g[v]=chosen[i]+(1<<h)+(chosenBits[i]<<(h+1));
        EACH(j,g[v])g[j]|=1<<v;
        group|=code[chosen[0]]^code[chosen[i]];
    }
    if(!group)return;
    for(int i=0;i<18;i++){
       int k=pop(g[i]);if(k<6||k>13)return;
       for(int j=0;j<i;j++){
           int v=pop(g[i]^g[j]);if(bit(g[i],j))v=19-v;
           if(v<3||v>16)return;
       }
    }
    numroots++;
    numvalid++;
    Arm a={};
    for(int i=0;i<18;i++)if(i!=h&&pop(g[i])==6){
       if(core_check(g,i)!=4)a.hard[i]=1;
       tot5++;
    }
    for(int i=0;i<d;i++){a.x[i]=chosen[i];a.e[i]=g[h+1+i]>>(h+1);}
    for(int i=0;i<h;i++)a.w[i]=g[i]>>(h+1);
    for(int i=1;i<6;i++)for(int j=0;j<h;j++)a.m[i][j]=(twice[j][a.x[i]]-twice[j][a.x[0]])/2;
    arms[group].push_back(a);
}
bool independent;
int rk[N];
static short memo[4096][4096];
int dist(int x,int y){return memo[x][y];}
static vector<Option> scratch[12];
bool minor_mask(int x,int a){return rk[x]<rk[a];}
void extend(int t,const vector<Option>& opts){
    ++visits[t];
    const int left=d-t, sz=int(opts.size());
    if(sz<left)return;
    for(int j=0;j<t;j++){
        int deficit=need[chosen[j]]-deg[j];
        if(deficit>left)return;
        // Counting two options for the same mask separately can only
        // overestimate the number of potential neighbours.
        if(deficit>0){
            for(const auto& b:opts)if(bit(b.edges,j) && --deficit==0)break;
            if(deficit>0)return;
        }
    }
    if(independent&&d==5&&t>=2){
        int hist[32]={}; ++hist[0];++hist[(1<<t)-1];
        for(int j=0;j<h;j++){
            int z=0;for(int k=0;k<t;k++)z|=bit(chosen[k],j)<<k;
            if(++hist[z]>(1<<left))return;
        }
    }

    int active=0;
    for(int j=1;j<t;j++){
        int z=code[chosen[j]]^code[chosen[0]];
        if(z&&active&&z!=active)return;
        active|=z;
    }
    for(int j=0;j<t;j++)if(deg[j]>upper[chosen[j]])return;
    for(int i=0;i<h;i++){
       int v=0;for(int j=0;j<t;j++)v+=bit(chosen[j],i);
       if(v>rhi[i]||v+left<rlo[i])return;
    }
    if(!left){if(pivot[t-1]==D)found();return;}
    auto &next=scratch[t+1];
    for(int i=0;i<=(t==1 && !independent?sz-1:sz-left);i++){
        const Option &a=opts[i];
        if(pop(a.edges)+left-1<need[a.x])continue;

        if(t>1 && need[a.x]>pop(a.edges)){
           int req=need[a.x]-pop(a.edges);
           for(auto &b:opts)if(dist(a.x,b.x)>2*D && --req==0)break;
           if(req>0)continue;
        }
        if(t==1 && !independent && !(a.edges && (rk[a.x]>rk[chosen[0]])))continue;
        int start=(t==1 && !independent)?0:i+1;
        if(t!=1||independent)while(start<sz && opts[start].x==a.x)++start;
        if(sz-start<left-1)continue;
        int col=code[a.x]^code[chosen[0]];
        if(active&&col&&col!=active)continue;
        col|=active;
        if(pop(a.edges)>upper[a.x])continue;
        next.clear();
        if(left>1)for(int j=start;j<sz;j++){
            const Option &b=opts[j];
            if(t==1&&!independent&&(b.x==a.x||(b.edges && rk[b.x]>rk[a.x])))continue;
            int r=dist(a.x,b.x);if(r<=0)continue;
            if(col&&code[b.x]!=code[chosen[0]]&&(code[b.x]^code[chosen[0]])!=col)continue;
            int len=pop(a.x^b.x)+pop(a.edges^b.edges);
            bool ne=(len+(independent?0:left-2)>=3), ed=(!independent&&len<=14&&r>2*D&&!minor_mask(a.x,chosen[0])&&!minor_mask(b.x,chosen[0]));
            if(!(ne||ed))continue;

            // Gram entry before eliminating earlier columns, taking
            // the edge a-b absent. If present, add D before elimination.
            int u=dist(chosen[0],a.x)+dist(chosen[0],b.x)-r;
            require(u%2==0,"parity");
            int z=u/2-D*(bit(a.edges,0)+bit(b.edges,0));
            for(int k=1;k<t;k++)
                z=divide(Z(pivot[k])*z-Z(a.off[k])*b.off[k],pivot[k-1]);
            // With edge a-b present the eliminated entry increases
            // by pivot[t-1], since elimination scales that term linearly.
            for(int e=0;e<=1 && r>2*D*e;e++){
                // |w| <= 2*10^9, so its square fits in Z. A surviving
                // entry has |w| < 10^9 by the positive minor test.
                if(!(e?ed:ne))continue; int w=z+e*pivot[t-1];
                Z num=Z(a.diag)*b.diag-Z(w)*w;
                if(num<=0)continue;
                if(left==2&&num!=Z(D)*pivot[t-1])continue;
                Option c=b;
                c.edges|=e<<t;
                c.off[t]=w;
                c.diag=divide(num,pivot[t-1]);
                next.push_back(c);
            }
        }
        if(int(next.size())<left-1)continue;
        chosenBits[t]=a.edges;chosen[t]=a.x; pivot[t]=a.diag; deg[t]=pop(a.edges);
        for(int j=0;j<t;j++)deg[j]+=bit(a.edges,j);
        extend(t+1,next);
        for(int j=0;j<t;j++)deg[j]-=bit(a.edges,j);
    }
}

void check_B(){
  inverse();require(D==4,"D");
  for(int i=0;i<h;i++)for(int x=1;x<L;x++)
     twice[i][x]=twice[i][x&(x-1)]+2*M[i][low(x)];
  for(int x=0;x<L;x++){
     if(x){
       int i=low(x);norm2[x]=norm2[x&(x-1)]+M[i][i]+twice[i][x&(x-1)];
     }
     int c=0;
     for(int i=0;i<h;i++)c|=((twice[i][x]/2)&3)<<(2*i);
     code[x]=c;
     compatible[x].clear();
     int w=pop(x);need[x]=max({0,5-w,w+d-15});upper[x]=min({d-1,12-w,d+w-2});
     live[x]=need[x]<=upper[x];
  }
  differences(0,0,0,0);
  for(int x=0;x<L;x++){
      auto &v=compatible[x];
      v.erase(remove_if(v.begin(),v.end(),[](int y){return !live[y];}),v.end());
      rk[x]=int(v.size())*L+x;
      if(!live[x])continue;
      for(int y:v){int r=distance_num(x,y);require(0<r&&r<=32767,"cache");memo[x][y]=r;}
  }
  vector<Option> opts;
  for(int z=0;z<=(d==5);z++){
     independent=z;
     for(int x=0;x<L;x++)if(live[x]&&compatible[x].size()>=d-1){
       if(independent&&need[x])continue;
       if(!independent){
          if(!upper[x])continue;
          bool ok=false;
          for(int y:compatible[x])if(memo[x][y]>2*D&&rk[y]>rk[x]&&upper[y]){ok=true;break;}
          if(!ok)continue;
       }
       opts.clear();
       for(int y:compatible[x]){
          if((need[y]&&minor_mask(y,x))||(independent&&(pop(x^y)<3||need[y]||minor_mask(y,x))))continue;
          int r=memo[x][y];
          opts.push_back({y,0,r,{}});
          if(!independent&&upper[y]&&r>2*D&&!minor_mask(y,x))opts.push_back({y,1,r-2*D,{}});
       }
       if(int(opts.size())<d-1)continue;
       chosen[0]=x;deg[0]=0;pivot[0]=D;extend(1,opts);
     }
  }
  for(int x=0;x<L;x++)if(live[x])for(int y:compatible[x])memo[x][y]=0;
}
#include "extra.h"
#include "join6.h"
void run(int b,int range){
   d=b;h=17-b;L=1<<h;
   ifstream f("H"+to_string(b)+".txt");require(bool(f),"input");
   int cnt=0;long long pairnum=0;
   while(f>>B[0]){
       for(int i=1;i<h;i++)require(bool(f>>B[i]),"incomplete core");
       if(range&&cnt==range)break;cnt++;
       arms.clear();
       for(int i=0;i<h;i++){
          int k=pop(B[i]);rlo[i]=max(0,6-k);rhi[i]=min({d,13-k,k+d-3});
       }
       bool ok=true;for(int i=0;i<h;i++)if(rlo[i]>rhi[i])ok=false;
       if(ok)check_B();
       long long cur=0;
       for(auto& [g,v]:arms){auto n=v.size();pairnum+=n*(n+1)/2;cur+=n;}
       if(cur)++totcores;
       for(auto &[key,v]:arms)for(int i=0;i<int(v.size());i++)for(int j=0;j<=i;j++)join(v[i],v[j]);
       if(cnt%100==0||cnt==range)report();
       if(cnt<=10||cnt%100==0)cerr<<"b="<<b<<" n="<<cnt<<" time="<<clock()*.001<<" leaves="<<leaves<<" roots="<<numroots<<" valid="<<numvalid<<" here="<<cur<<" pairs="<<pairnum<<" cores="<<totcores<<" deg6="<<tot5<<endl;
   }
   require(cnt==6766,"core inputs");report();cerr<<"final H="<<cnt<<" leaves="<<leaves<<" roots="<<numroots<<" valid="<<numvalid<<" pairs="<<pairnum<<" cores="<<totcores<<" deg6="<<tot5<<endl;
}
}
int main(){low::run(6,0);low::extra::finish();}
