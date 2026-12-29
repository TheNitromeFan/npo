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
vector<Graph> reps;
unordered_multimap<uint64_t,int> index;
int chosenBits[11], stepNo, H5;
long long leaves;
int rootCount;
int rlo[16],rhi[16],pcount[16][16];
void found(){
    leaves++;
    Graph g;
    for(int i=0;i<h;i++)g.row[i]=B[i];
    for(int i=0;i<d;i++){
        int v=h+1+i;
        g.row[v]=chosen[i]+(1<<h)+(chosenBits[i]<<(h+1));
        EACH(j,g.row[v])g.row[j]|=1u<<v;
    }
    Labels x(g,H5);auto range=index.equal_range(x.hash);
    for(auto it=range.first;it!=range.second;++it){
        auto &k=reps[it->second]; Labels y(k,H5);int image[23];
        if(isomorphic(g,x,k,y,H5,0,(1u<<H5)-1,image))return;
    }
    Pivot pp(g,H5,false);require(pp.q==5,"invalid graph");
    index.emplace(x.hash,reps.size()); reps.push_back(g);
}

// t vertices of C are fixed. Gram coordinates are differences from vertex 0.
// The options for one column occur consecutively. Each retains all choices
// of edges to the t vertices that have survived positive definiteness.

bool independent;
int rk[N],W[N],cap[N];
using I=short;
static I memo[8192][8192];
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
    // If k is the degree of u inside B, the number s of columns
    // hitting u must satisfy d-k <= s <= 15-h+k (duplicate test).
    for(int i=0;i<h;i++){
        int s=0,k=pop(B[i]);
        for(int j=0;j<t;j++)s+=bit(chosen[j],i);
        if(s+left<rlo[i] || s>rhi[i])return;
    }
    if(independent&&t>=2){
        int hist[32]={}; ++hist[0];++hist[(1<<t)-1];
        for(int j=0;j<h;j++){
            int z=0;for(int k=0;k<t;k++)z|=bit(chosen[k],j)<<k;
            if(++hist[z]>(1<<left))return;
        }
    }
    if(t>=2){
        int mask[23]={};
        for(int j=0;j<t;j++){
            mask[j]=chosenBits[j];
            EACH(i,mask[j]) if(i<(unsigned)j)mask[i]|=1<<j;
        }
        for(int j=0;j<t;j++)for(int i=0;i<j;i++){
            int s=pop(chosen[i]^chosen[j])+pop(mask[i]^mask[j]);
            if(bit(mask[j],i)?s>h+2:s+left<d)return;
        }
        for(int i=0;i<h;i++){
            int w=0;for(int j=0;j<t;j++)w|=bit(chosen[j],i)<<j;
            mask[i+t]=w;
            for(int j=0;j<t;j++){
                int s=pop(B[i]^chosen[j])+1+pop(w^mask[j]);
                if(bit(w,j)?s>h+2:s+left<d)return;
            }
            for(int j=0;j<i;j++){
                int s=pop(B[i]^B[j])+pop(w^mask[t+j]);
                if(bit(B[i],j)?s>h+2:s+left<d)return;
            }
        }
    }
    if(!left){found();return;}
    auto &next=scratch[t+1];
    for(int i=0;i<=(t==1 && !independent?sz-1:sz-left);i++){
        const Option &a=opts[i];
        if(pop(a.edges)+left-1<need[a.x])continue;
        if(t>1 && need[a.x]>pop(a.edges)){
           int req=need[a.x]-pop(a.edges);
           for(auto &b:opts)if(memo[a.x][b.x]>2*D && --req==0)break;
           if(req>0)continue;
        }
        if(t==1 && !independent && !(a.edges && (a.x==L-1-chosen[0]||rk[a.x]>rk[chosen[0]])))continue;
        int start=(t==1 && !independent)?0:i+1;
        if(t!=1||independent)while(start<sz && opts[start].x==a.x)++start;
        if(sz-start<left-1)continue;
        next.clear();
        for(int j=start;j<sz;j++){
            const Option &b=opts[j];
            if(t==1&&!independent&&(b.x==a.x||(b.edges && rk[b.x]>rk[a.x])))continue;
            int r=memo[a.x][b.x];if(r<=0)continue;
            int len=pop(a.x^b.x)+pop(a.edges^b.edges);
            bool ne=(len+left-2>=d), ed=(!independent&&len<=h&&r>2*D);
            if(!(ne||ed))continue;

            // Gram entry before eliminating earlier columns, taking
            // the edge a-b absent. If present, add D before elimination.
            int u=memo[chosen[0]][a.x]+memo[chosen[0]][b.x]-r;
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
    require(L<=8192,"order"); inverse();
    for(int i=0;i<h;i++)for(int x=1;x<L;x++)
        twice[i][x]=twice[i][x&(x-1)]+2*M[i][low(x)];
    for(int x=0;x<L;x++){
        if(x){
            int i=low(x);
            norm2[x]=norm2[x&(x-1)]+M[i][i]+twice[i][x&(x-1)];
        }
        compatible[x].clear();
        live[x]=true;
        // Min degree: 1+|x|+c >= d. Edge pivot: d+1+|x|+c-2c <= 17.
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
        ord.push_back(x);W[x]=pop(x);
        for(int y:compatible[x])if(live[y]){
            int r=distance_num(x,y);require(0<r&&r<=32767,"cached distance");
            memo[x][y]=r;
        }
    }
    sort(ord.begin(),ord.end(),[](int x,int y){int a=compatible[x].size(),b=compatible[y].size();return a<b||(a==b&&min(x,L-1-x)<min(y,L-1-y));});
    for(int i=0;i<(int)ord.size();i++)rk[ord[i]]=i;
    for(int x:ord){
        auto& nb=compatible[x];
        nb.erase(remove_if(nb.begin(),nb.end(),[](int y){return !live[y];}),nb.end());
        sort(nb.begin(),nb.end(),[](int i,int j){return rk[i]<rk[j];});
    }
    vector<Option> opts;
    for(int z=0;z<=(d<=5);z++){
      independent=z;
      for(int x:ord){
        if(x>L-1-x)continue; // complement preserves order modulo complementary ties
        if(independent&&need[x])continue;
        if(!independent){
          bool ok=false;
          for(int y:compatible[x])if(y!=L-1-x&&memo[x][y]>2*D&&min(x,L-1-x)!=min(y,L-1-y)&&rk[y]>rk[x]){ok=true;break;}
          if(!ok&&memo[x][L-1-x]<=2*D)continue;
        }
        opts.clear();
        for(int y:compatible[x]){
            if(independent&&(need[y]||(y!=L-1-x&&rk[y]<rk[x])))continue;
            int r=memo[x][y];
            opts.push_back({y,0,r,{}});
            if(!independent && r>2*D)opts.push_back({y,1,r-2*D,{}});
        }
        if(int(opts.size())<d-1)continue;
        chosen[0]=x;deg[0]=0;pivot[0]=D;
        extend(1,opts);
      }
    }
    for(int x:ord)for(int y:compatible[x])memo[x][y]=0;

}


void run(int htarget,int kmin,int kmax,int range){
    H5=htarget;
    for(int k=kmin;k<=kmax;k++){
        d=k;h=H5-1-d;L=1<<h;
        fill(visits,visits+12,0);int used=0, total=0;leaves=0;
        ifstream f("../local/graphs0_4_"+to_string(h)+".txt");
        int singular=0;
        while(f>>B[0]){
            for(int i=1;i<h;i++)f>>B[i];++total;
            if(range && total>range)break;
            bool ok=true;
            for(int i=0;i<h;i++){
                int r=pop(B[i]);
                rlo[i]=max(0,d-r);rhi[i]=min(d,r);
                if(rlo[i]>rhi[i])ok=false;
                if(rlo[i]==rhi[i] && h-r+rlo[i]==15 && !(rlo[i]==5||rlo[i]==6||rlo[i]==8))ok=false;
            }
            if(!ok)continue;
            ++used;
            if(h<=15){
               Graph g;for(int j=0;j<h;j++)g.row[j]=B[j];Pivot p(g,h,false);
               if(p.rank<h||p.q!=4){singular++;continue;}
            }
            check_B();
            if(used%50==0)cerr<<"used "<<used<<" t="<<clock()*.001<<" reps="<<reps.size()<<endl;
        }
        cerr<<"H="<<H5<<" deg "<<d<<" total="<<total<<" used="<<used<<" singular="<<singular<<" leaves="<<leaves<<" unique="<<reps.size()<<" t="<<clock()*.001<<" nodes: ";
        for(int i=1;i<=d;i++)cerr<<visits[i]<<" ";cerr<<endl;
        ofstream of("Q"+to_string(H5)+"_"+to_string(d)+"_"+to_string(range)+".txt");
        for(auto &g:reps){for(int j=0;j<H5;j++)of<<g.row[j]<<" ";of<<"\n";}
        reps.clear();index.clear();
    }
}
}
int main(int argc,char**argv){low::run(atoi(argv[1]),atoi(argv[2]),atoi(argv[3]),argc>4?atoi(argv[4]):0);}
