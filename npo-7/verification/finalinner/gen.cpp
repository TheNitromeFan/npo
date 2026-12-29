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
int twice[H][N],norm2[N],need[N];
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
        if(r<=0)return;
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
vector<Graph> representatives;
unordered_multimap<uint64_t,int> index;
ofstream out;
int best;
using U=uint64_t;
struct Signature{
    U c[19],hash;
    int p[19];
    Signature(const Graph& g){
        hash=0;
        for(int i=0;i<19;i++){
            U w=0;
            for(int j=0;j<19;j++)if(j!=i){
                int v=pop(g.row[i]^g.row[j]);
                if(bit(g.row[i],j))v=19-v;
                w+=1ull<<(3*v);
            }
            w=(w^(w>>26))*0x9e3779b97f4a7c15ULL;
            c[i]=w;
            hash+=(w^(w>>31))*w;
            p[i]=i;
        }
    }
    void order(){
        sort(p,p+19,[&](int i,int j){return c[i]<c[j];});
    }
};
bool iso(const Graph& a,const Signature& x,const Graph& b,const Signature& y,int depth,int left,int *f){
    if(depth==19)return true;
    int i=x.p[depth];
    EACH(j,left){
        if(x.c[i]!=y.c[j])continue;
        bool ok=true;
        if(depth){
            int u=x.p[0],v=f[u];
            int s=a.row[i]^a.row[u],t=b.row[j]^b.row[v];
            if(bit(s,u)!=bit(t,v))t=~t;
            for(int k=1;k<depth;k++){
                int w=x.p[k];
                if(bit(s,w)!=bit(t,f[w])){ok=false;break;}
            }
        }
        if(ok){
            f[i]=j;
            if(iso(a,x,b,y,depth+1,left^(1<<j),f))return true;
        }
    }
    return false;
}
void found(){
    leaves++;
    Graph g;
    for(int i=0;i<h;i++)g.row[i]=B[i];
    for(int i=0;i<d;i++){
        int v=h+1+i;
        g.row[v]=chosen[i]+(1<<h)+(chosenBits[i]<<(h+1));
        EACH(j,g.row[v])g.row[j]|=1u<<v;
    }
    Signature x(g);
    auto range=index.equal_range(x.hash);
    if(range.first!=range.second){
        x.order();
        for(auto it=range.first;it!=range.second;++it){
            auto &k=representatives[it->second]; Signature y(k);int image[23];
            if(iso(g,x,k,y,0,(1u<<19)-1,image))return;
        }
    }
    int det=pivot[d-1];
    Pivot z(g,18,false);
    require(z.q==5&&z.rank==18&&abs(z.den)==det&&det>threshold,"leaf check");
    best=max(best,det);
    for(int i=0;i<18;i++)out<<g.row[i]<<" ";
    out<<"\n";
    index.emplace(x.hash,representatives.size()); representatives.push_back(g);
}
constexpr U bad=0x8888888888888888ULL;
U expand[N], colbase[N], rowl[12], rowh[12], col[12][12];
constexpr int K=7;
U pairbase[N][K], pairs[12][K];
int K0;
int mstep[12][12];
// Budgets for degrees in B, B-B distances and B-C distances.
void setup(){
    rowl[0]=rowh[0]=0;
    for(int i=0;i<h;i++){
        rowl[0]|=U(d-rlo[i])<<(4*i);
        rowh[0]|=U(rhi[i])<<(4*i);
    }
    int items=0, iv[110], jv[110], ev[110];
    for(int k=0;k<K;k++)pairs[0][k]=0;
    for(int s=0;s<d;s++)for(int i=0;i<h;i++)for(int j=0;j<i;j++){
        int ed=bit(B[i],j);
        int slack=pop(B[i]^B[j]);
        if(ed)slack=h+2-slack;
        if(slack!=s)continue;
        iv[items]=i;jv[items]=j;ev[items]=ed;
        pairs[0][items/16]|=U(slack)<<(4*(items%16));items++;
    }
    K0=(items+15)/16;
    for(int x=0;x<L;x++){
        expand[x]=colbase[x]=0;
        for(int i=0;i<h;i++){
            if(bit(x,i))expand[x]|=1ull<<(4*i);
            int r=pop(x^B[i]);
            int slack=bit(x,i)?h-r:r;
            colbase[x]|=U(min(slack,7))<<(4*i);
        }
        for(int k=0;k<K0;k++)pairbase[x][k]=0;
        for(int k=0;k<items;k++){
            if((bit(x,iv[k])^bit(x,jv[k]))==ev[k])pairbase[x][k/16]|=1ull<<(4*(k%16));
        }
    }
}
inline bool admissible(int t,int x,int e){
    U a=rowl[t]-expand[L-1-x], b=rowh[t]-expand[x];
    if((a|b)&bad)return false;
    rowl[t+1]=a;rowh[t+1]=b;
    for(int k=0;k<K0;k++){
        U val=pairs[t][k]-pairbase[x][k];if(val&bad)return false;
        pairs[t+1][k]=val;
    }
    U current=colbase[x];
    for(int i=0;i<t;i++){
        int edge=bit(e,i);
        int label=x^chosen[i]^(edge?0:L-1);
        U diff=expand[label];
        U value=col[t][i]-diff;
        current-=diff;
        if((value|current)&bad)return false;
        col[t+1][i]=value;
        int u=mstep[t][i]|(edge<<t);
        int s=pop(x^chosen[i])+pop(u^e);
        if(edge?s>h+2:s+d-t-1<d)return false;
        mstep[t+1][i]=u;
    }
    col[t+1][t]=current;mstep[t+1][t]=e;
    return true;
}


// t vertices of C are fixed. Gram coordinates are differences from vertex 0.
// The options for one column occur consecutively. Each retains all choices
// of edges to the t vertices that have survived positive definiteness.

bool independent;
int rk[N],cap[N];
bool minor_mask(int x,int a){
    return x!=L-1-a&&rk[x]<rk[a];
}
int f_img[16], cnt_aut, permute[N];
void get_auto(int depth,int left,const Labels &x){
    if(cnt_aut>=2000)return;
    if(depth==h){
        if(cnt_aut++){
            for(int i=1;i<L;i++)permute[i]=permute[i&(i-1)]|(1<<f_img[low(i)]);
            for(int i=0;i<L/2;i++){
                int j=permute[i];
                if(min(j,L-1-j)<i)cap[i]=1;
            }
        }
        return;
    }
    int i=x.idx[depth];
    EACH(j,left){
        if(x.c[i]!=x.c[j])continue;
        bool ok=true;
        for(int z=0;z<depth;z++){
            int k=x.idx[z];
            if(bit(B[i],k)!=bit(B[j],f_img[k])){ok=false;break;}
        }
        if(ok){
            f_img[i]=j;
            get_auto(depth+1,left^(1<<j),x);
        }
    }
}
// The automorphisms found suffice to remove some redundant anchors.
void auto_map(){
    fill(cap,cap+L,0);cnt_aut=0;
    Graph g;for(int i=0;i<h;i++)g.row[i]=B[i];
    Labels x(g,h);get_auto(0,L-1,x);
}

using I=short;
static I memo[8192][8192];
int dist(int x,int y){return h>13?distance_num(x,y):memo[x][y];}
static vector<Option> scratch[12];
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
    if(t>=3){
        for(int j=1;j<t-1;j++)for(int i=0;i<j;i++){
            int v=pop(chosen[i]^chosen[j])+pop(mstep[t][i]^mstep[t][j]);
            if(bit(chosenBits[j],i)?v>h+2:v+left<d)return;
        }
    }
    if(!left){found();return;}
    // The remaining Schur complement is positive definite. Its
    // diagonal entries equal option.diag/pivot[t-1]. Use the largest
    // possible product without presuming compatibility of the options.
    int top[4]={};
    for(const auto &a:opts){
        int z=a.diag;
        if(z>top[left-1]){
            for(int k=0;k<left;k++)if(z>top[k])swap(z,top[k]);
        }
    }
    __int128 maximal=1, bound=threshold;
    for(int k=0;k<left;k++){
        maximal*=top[k];if(k)bound*=pivot[t-1];
    }
    if(maximal<=bound)return;
    auto &next=scratch[t+1];
    for(int i=0;i<=(t==1 && !independent?sz-1:sz-left);i++){
        const Option &a=opts[i];
        if(pop(a.edges)+left-1<need[a.x])continue;
        // Here this specific option must be selected.
        if((maximal/top[left-1])*a.diag<=bound)continue;
        if(t>1 && need[a.x]>pop(a.edges)){
           int req=need[a.x]-pop(a.edges);
           for(auto &b:opts)if(dist(a.x,b.x)>2*D && --req==0)break;
           if(req>0)continue;
        }
        if(t==1 && !independent && !(a.edges && (a.x==L-1-chosen[0]||rk[a.x]>rk[chosen[0]])))continue;
        int start=(t==1 && !independent)?0:i+1;
        if(t!=1||independent)while(start<sz && opts[start].x==a.x)++start;
        if(sz-start<left-1)continue;
        if(!admissible(t,a.x,a.edges))continue;
        next.clear();
        if(left>1)for(int j=start;j<sz;j++){
            const Option &b=opts[j];
            if(t==1&&!independent&&(b.x==a.x||(b.edges && rk[b.x]>rk[a.x])))continue;
            int r=dist(a.x,b.x);if(r<=0)continue;
            int len=pop(a.x^b.x)+pop(a.edges^b.edges);
            bool ne=(len+(independent?0:left-2)>=d), ed=(!independent&&len<=h&&r>2*D&&!minor_mask(a.x,chosen[0])&&!minor_mask(b.x,chosen[0]));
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
                if(left==2&&num<=Z(threshold)*pivot[t-1])continue;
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
     inverse(); setup();
    for(int i=0;i<h;i++)for(int x=1;x<L;x++)
        twice[i][x]=twice[i][x&(x-1)]+2*M[i][low(x)];
    for(int x=0;x<L;x++){
        if(x){
            int i=low(x);
            norm2[x]=norm2[x&(x-1)]+M[i][i]+twice[i][x&(x-1)];
        }
        compatible[x].clear();
        live[x]=true;
        // The two anchor vertices give 1+|x|+c >= d and d+1+|x|-c <= h+2.
        need[x]=max({0,d-1-pop(x),d-1-h+pop(x)});
    }
    differences(0,0,0,0);
    // Iteratively discard columns with too few possible partners or edges.
    bool changed=true;
    while(changed){
        changed=false;
        for(int x=0;x<L;x++)if(live[x]){
            int cnt=0,edges=0;
            for(int y:compatible[x])if(live[y]){
                ++cnt;
                edges+=distance_num(x,y)>2*D;
                if(cnt>=d-1 && edges>=need[x])break;
            }
            if(cnt<d-1 || edges<need[x]){live[x]=false;changed=true;}
        }
    }
    vector<int> ord;
    for(int x=0;x<L;x++)if(live[x]){
        ord.push_back(x);
        for(int y:compatible[x])if(live[y]){
            int r=distance_num(x,y);require(0<r&&r<=32767,"cached distance");
            if(h<=13)memo[x][y]=r;
        }
    }
    sort(ord.begin(),ord.end(),[](int x,int y){int a=compatible[x].size(),b=compatible[y].size();return a<b||(a==b&&min(x,L-1-x)<min(y,L-1-y));});
    for(int i=0;i<(int)ord.size();i++)rk[ord[i]]=i;
    auto_map();
    for(int x:ord){
        auto& nb=compatible[x];
        nb.erase(remove_if(nb.begin(),nb.end(),[](int y){return !live[y];}),nb.end());
        sort(nb.begin(),nb.end(),[](int i,int j){return rk[i]<rk[j];});
    }
    vector<Option> opts;
    for(int z=0;z<=(d<=5);z++){
      independent=z;
      for(int x:ord){
        if(x>L-1-x || cap[x])continue; // complement preserves order modulo complementary ties
        if(independent&&need[x])continue;
        if(!independent){
          bool ok=false;
          for(int y:compatible[x])if(y!=L-1-x&&dist(x,y)>2*D&&min(x,L-1-x)!=min(y,L-1-y)&&rk[y]>rk[x]){ok=true;break;}
          if(!ok&&dist(x,L-1-x)<=2*D)continue;
        }
        opts.clear();
        for(int y:compatible[x]){
            if(need[y]&&minor_mask(y,x))continue;
            if(independent&&(pop(x^y)<d||need[y]||(y!=L-1-x&&rk[y]<rk[x])))continue;
            int r=dist(x,y);
            opts.push_back({y,0,r,{}});
            if(!independent && r>2*D && !minor_mask(y,x))opts.push_back({y,1,r-2*D,{}});
        }
        if(int(opts.size())<d-1)continue;
        if(!admissible(0,x,0))continue;
        chosen[0]=x;deg[0]=0;pivot[0]=D;
        extend(1,opts);
      }
    }
    if(h<=13)for(int x:ord)for(int y:compatible[x])memo[x][y]=0;

}


void run(int htarget,int kmin,int kmax,int range){
    H5=htarget;require(H5==18&&kmax<=5&&kmin>=3,"target order");
    for(int k=kmin;k<=kmax;k++){
        d=k;h=H5-1-d;L=1<<h;threshold=initial;best=0;
        representatives.clear();index.clear();
        out.open("G"+to_string(d)+"_min"+to_string(initial+1)+"_"+to_string(range)+".txt");
        require(bool(out),"file open");
        fill(visits,visits+12,0);int used=0, total=0;leaves=0;
        ifstream f("../local/graphs0_4_"+to_string(h)+".txt");
        int singular=0; require(bool(f),"base input");
        while(f>>B[0]){
            for(int i=1;i<h;i++)require(bool(f>>B[i]),"incomplete base");++total;
            if(range && total>range)break;
            bool ok=true;
            for(int i=0;i<h;i++){
                int r=pop(B[i]);
                rlo[i]=max(0,d-r);rhi[i]=min(d,r);
                if(rlo[i]>rhi[i])ok=false;

            }
            if(!ok)continue;
            ++used;
            if(h<=15){
               Graph g;for(int j=0;j<h;j++)g.row[j]=B[j];Pivot p(g,h,false);
               require(p.rank==h&&p.q==4,"base inertia");
            }
            check_B();
            if(used%20==0){cerr<<"d="<<d<<" used "<<used<<" t="<<clock()*.001<<" reps="<<representatives.size()<<" D="<<best<<endl;out.flush();}
        }
        cerr<<"H="<<H5<<" deg "<<d<<" total="<<total<<" used="<<used<<" singular="<<singular<<" leaves="<<leaves<<" threshold="<<threshold<<" t="<<clock()*.001<<" nodes: ";
        for(int i=1;i<=d;i++)cerr<<visits[i]<<" ";cerr<<endl;
        out.close();require(bool(out),"write error");
        cerr<<"s="<<d<<" reps="<<representatives.size()<<" maxdet="<<best<<endl;
        int counts[]={110,993,3962};if(!range)require(used==counts[d-3],"base count");
    }
}
}
int main(int argc,char**argv){
    require(argc>=2&&argc<=5,"usage: gen minimum [smin [smax [range]]]");
    low::initial=atoi(argv[1])-1;
    require(low::initial>=1&&low::initial<=1000000,"threshold");
    low::run(18,argc>2?atoi(argv[2]):3,argc>3?atoi(argv[3]):5,argc>4?atoi(argv[4]):0);
}
