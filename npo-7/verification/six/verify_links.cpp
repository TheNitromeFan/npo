/*
  Verify the finite step for the exclusion of maximum balanced counts 20 and 21.
  g++ -O3 -march=native -std=c++17 verify_links.cpp -o verify_links
  No input files, no floating-point decisions, no external libraries.
  See the accompanying proof for the definitions and the spectral step.
  The graph census reuses the q<=4 code of the f(5) verifier.

  A graph is stored as adjacency row masks. nu counts the NONPOSITIVE
  eigenvalues. For a signed matrix with diagonal 1, a pair link consists
  of all vertices making a positive sign product with that pair.
  1. Enumerate nu<=4 graphs by minimum-degree extension.
  2. In the signed representation of a nu<=5 graph on m=20,21 vertices,
     choose a maximum link. Use its nu<=4 graph to generate candidates.
  3. Reorient at all m+1 choices of apex to recover the ordinary graphs.
  4. Try these graphs as maximum links for nu<=6 at order 29.
*/
#include <fstream>
#include <array>
#include <cstdlib>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;
using Mask = unsigned;
using Z = long long;
constexpr int M = 23;
static_assert(numeric_limits<Mask>::digits >= M);
using Matrix = Z[M][M];

void require(bool ok, const char* msg) {
    if (!ok) { cerr << "FAIL: " << msg << endl; exit(1); }
}
int size_of(Mask s) { return __builtin_popcount(s); }
#define EACH(i,S) for (Mask bits_##i=(S), i; bits_##i && (i=__builtin_ctz(bits_##i),true); bits_##i&=bits_##i-1)

// Every potentially unbounded arithmetic operation in the linear algebra is
// checked. An overflow, zero divisor or inexact division aborts the proof.
Z add(Z a, Z b) {
    Z c; require(!__builtin_add_overflow(a,b,&c), "addition overflow"); return c;
}
Z sub(Z a, Z b) {
    Z c; require(!__builtin_sub_overflow(a,b,&c), "subtraction overflow"); return c;
}
Z mul(Z a, Z b) {
    Z c; require(!__builtin_mul_overflow(a,b,&c), "multiplication overflow"); return c;
}
Z step(Z x, Z p, Z y, Z z, Z prev) {
    Z t = sub(mul(x,p),mul(y,z));
    require(prev != 0 && !(prev == -1 && t == numeric_limits<Z>::min()), "invalid divisor");
    require(t % prev == 0, "inexact division");
    return t / prev;
}

struct Graph {
    Mask row[M] = {};
    int entry(int n, int i, int j) const {
        // Optional cone vertex at position n.
        return i == n || j == n ? i != j : (row[i] >> j) & 1;
    }
};

// Fraction-free symmetric elimination. At each step the active block is the
// Schur complement multiplied by the previous pivot numerator. Applied to a
// border u, b[i] dot u is its scaled coordinate at pivot i (or in the final
// zero block). Rows already pivoted are frozen in b.
struct Pivot {
    Matrix a = {}, b = {};
    int m, rank = 0, q;
    Z den = 1;
    Pivot(const Graph& g, int n, bool cone) : m(n+cone) {
        require(m <= M, "matrix too large");
        for (int i=0; i<m; ++i) {
            b[i][i]=1;
            for (int j=0; j<m; ++j) a[i][j]=g.entry(n,i,j);
        }
        int positives=0;
        while (rank<m) {
            int h=rank, i=h;
            while (i<m && !a[i][i]) ++i;
            if (i==m) {
                // All active diagonals vanish. A nonzero off-diagonal gives
                // a nonzero diagonal by replacing e_j by e_j + e_k.
                int j,k=0;
                for (j=h; j<m; ++j) {
                    for (k=j+1; k<m && !a[j][k]; ++k) {}
                    if (k<m) break;
                }
                if (j==m) break;
                for (int l=h; l<m; ++l) a[j][l]=add(a[j][l],a[k][l]);
                for (int l=h; l<m; ++l) a[l][j]=add(a[l][j],a[l][k]);
                for (int l=0; l<m; ++l) b[j][l]=add(b[j][l],b[k][l]);
                i=j;
            }
            if (i!=h) {
                for (int l=h; l<m; ++l) swap(a[i][l],a[h][l]);
                for (int l=h; l<m; ++l) swap(a[l][i],a[l][h]);
                for (int l=0; l<m; ++l) swap(b[i][l],b[h][l]);
            }
            Z p=a[h][h];
            require(p!=0, "zero pivot");
            positives += (p>0)==(den>0);
            for (int l=h+1; l<m; ++l) {
                Z w=a[l][h];
                for (int k=h+1; k<m; ++k) a[l][k]=step(a[l][k],p,w,a[h][k],den);
                for (int k=0; k<m; ++k) b[l][k]=step(b[l][k],p,w,b[h][k],den);
            }
            den=p;
            ++rank;
        }
        q=m-positives;
    }
    // Does a zero-diagonal border with neighbourhood mask s add a positive
    // eigenvalue? A nonzero component in the final null block always does.
    bool gains_positive(Mask s) const {
        Z diag=0, prev=1;
        for (int i=0; i<m; ++i) {
            Z w=0;
            EACH(j,s) w=add(w,b[i][j]);
            if (i>=rank) {
                if (w!=0) return true;
            } else {
                diag=step(diag,a[i][i],w,w,prev);
                prev=a[i][i];
            }
        }
        return diag!=0 && (diag>0)==(prev>0);
    }
    // For a nonsingular cone A, return D=|det(A)| and B=D*A^{-1}.
    // Verify A*B = D*I directly before using the result.
    Z inverse(const Graph& g, Matrix& B) const {
        require(rank==m, "singular cone");
        Z D=den>0 ? den : sub(0,den);
        for (int i=0; i<m; ++i) for (int j=0; j<m; ++j) {
            Z val=0, prev=1;
            for (int k=0; k<m; ++k) {
                val=step(val,a[k][k],b[k][i],b[k][j],prev);
                prev=a[k][k];
            }
            B[i][j]=den>0 ? sub(0,val) : val;
        }
        for (int i=0; i<m; ++i) for (int j=0; j<m; ++j) {
            Z v=0;
            for (int k=0; k<m; ++k) if (g.entry(m-1,i,k)) v=add(v,B[k][j]);
            require(v==(i==j?D:0), "invalid inverse");
        }
        return D;
    }
};

// Graph hashing is only a speedup. It uses unsigned modular arithmetic.
// A graph is discarded only after an explicit isomorphism is found.
struct Labels {
    uint64_t c[M]={}, hash=0;
    int idx[M]={};
    Labels(const Graph& g,int n) {
        uint64_t t[M];
        for (int i=0; i<n; ++i) c[i]=(size_of(g.row[i])+23)*0x632be59bd9b4e019ULL;
        for (int k=0; k<4; ++k) {
            for (int i=0; i<n; ++i) {
                uint64_t v=c[i]*71371;
                EACH(j,g.row[i]) v+=c[j];
                t[i]=(v^(v>>32))*0xd6e8feb86659fd93ULL;
            }
            copy(t,t+n,c);
        }
        for (int i=0; i<n; ++i) { hash+=c[i]; idx[i]=i; }
        sort(idx,idx+n,[&](int i,int j){ return c[i]<c[j]; });
    }
};
bool isomorphic(const Graph& a,const Labels& x,const Graph& b,const Labels& y,
                int n,int depth,Mask left,int* image) {
    if (depth==n) return true;
    int i=x.idx[depth];
    EACH(j,left) {
        if (x.c[i]!=y.c[j]) continue;
        bool ok=true;
        for (int k=0; k<depth; ++k) {
            int l=x.idx[k];
            if (a.entry(n,i,l)!=b.entry(n,j,image[l])) { ok=false; break; }
        }
        if (!ok) continue;
        image[i]=j;
        if (isomorphic(a,x,b,y,n,depth+1,left^(1u<<j),image)) return true;
    }
    return false;
}

vector<Graph> extend(const vector<Graph>& source, int n, bool cone) {
    vector<Graph> out;
    unordered_multimap<uint64_t,size_t> seen;
    vector<Mask> by_size[M];
    for (Mask s=0; s<(1u<<n); ++s) by_size[size_of(s)].push_back(s);
    for (const Graph& g:source) {
        Pivot p(g,n,cone);
        require(p.q<=4+cone, "unexpected parent inertia");
        auto try_mask=[&](Mask s) {
            Mask border=cone ? s|(1u<<n) : s;
            if (p.q==4+cone && !p.gains_positive(border)) return;
            Graph h=g;
            h.row[n]=s;
            EACH(i,s) h.row[i]|=1u<<n;
            Labels x(h,n+1);
            auto range=seen.equal_range(x.hash);
            for (auto it=range.first; it!=range.second; ++it) {
                const auto& k=out[it->second];
                Labels y(k,n+1);
                int image[M];
                if (isomorphic(h,x,k,y,n+1,0,(1u<<(n+1))-1,image)) return;
            }
            seen.emplace(x.hash,out.size());
            out.push_back(h);
        };
        // Delete a minimum-degree vertex from any child. Its degree is at
        // most parent minimum + 1. In the equality case it must be adjacent
        // to every parent vertex of minimum degree.
        int mn=n;
        Mask lowest=0;
        for (int i=0; i<n; ++i) {
            int d=size_of(g.row[i]);
            if (d<mn) { mn=d; lowest=0; }
            if (d==mn) lowest|=1u<<i;
        }
        for (int d=0; d<=mn; ++d) for (Mask s:by_size[d]) try_mask(s);
        if (mn<n && size_of(lowest)<=mn+1)
            for (Mask s:by_size[mn+1]) if ((s&lowest)==lowest) try_mask(s);
    }
    return out;
}

namespace links {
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
unordered_multimap<uint64_t,int> dedup;
int chosenBits[11], H5;
long long leaves;

int rlo[16],rhi[16];
void found(){
    leaves++;
    Graph g;
    for(int i=0;i<h;i++)g.row[i]=B[i];
    for(int i=0;i<d;i++){
        int v=h+1+i;
        g.row[v]=chosen[i]+(1<<h)+(chosenBits[i]<<(h+1));
        EACH(j,g.row[v])g.row[j]|=1u<<v;
    }
    Labels x(g,H5);auto range=dedup.equal_range(x.hash);
    for(auto it=range.first;it!=range.second;++it){
        auto &k=reps[it->second]; Labels y(k,H5);int image[23];
        if(isomorphic(g,x,k,y,H5,0,(1u<<H5)-1,image))return;
    }
    Pivot pp(g,H5,false);require(pp.q==5,"invalid graph");
    dedup.emplace(x.hash,reps.size()); reps.push_back(g);
}

// t vertices of C are fixed. Gram coordinates are differences from vertex 0.
// The options for one column occur consecutively. Each retains all choices
// of edges to the t vertices that have survived positive definiteness.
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
    // hitting u must satisfy d-k <= s <= k (maximal link).
    for(int i=0;i<h;i++){
        int s=0;
        for(int j=0;j<t;j++)s+=bit(chosen[j],i);
        if(s+left<rlo[i] || s>rhi[i])return;
    }
    // In the switched graph all pairs lie in at most h balanced
    // triples. At a nonedge the completed row distance must be >=d,
    // and at an edge it must be <=h+2. Test partial distances.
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
    vector<Option> next;
    for(int i=0;i<=(t==1 && d>5?sz-1:sz-left);i++){
        const Option &a=opts[i];
        if(pop(a.edges)+left-1<need[a.x])continue;
        if(t>1 && need[a.x]>pop(a.edges)){
           int req=need[a.x]-pop(a.edges);
           for(auto &b:opts)if(distance_num(a.x,b.x)>2*D && --req==0)break;
           if(req>0)continue;
        }
        if(t==1 && d>5 && !(a.edges && a.x>chosen[0]))continue;
        int start=(t==1 && d>5)?0:i+1;
        if(t!=1||d<=5)while(start<sz && opts[start].x==a.x)++start;
        if(sz-start<left-1)continue;
        next.clear();
        for(int j=start;j<sz;j++){
            const Option &b=opts[j];
            if(t==1&&d>5&&(b.x==a.x||(b.edges && b.x>a.x)))continue;
            int len=pop(a.x^b.x)+pop(a.edges^b.edges);
            bool ne=(len+left-2>=d), ed=(len<=h);
            if(!(ne||ed))continue;
            int r=distance_num(a.x,b.x);
            if(r<=0)continue;
            // Gram entry before eliminating earlier columns, taking
            // the edge a-b absent. If present, add D before elimination.
            int u=distance_num(chosen[0],a.x)+distance_num(chosen[0],b.x)-r;
            require(u%2==0,"parity");
            int z=u/2-D*(bit(a.edges,0)+bit(b.edges,0));
            for(int k=1;k<t;k++)
                z=divide(Z(pivot[k])*z-Z(a.off[k])*b.off[k],pivot[k-1]);
            // With edge a-b present the eliminated entry increases
            // by pivot[t-1], since elimination scales that term linearly.
            for(int e=0;e<=1 && r>2*D*e;e++){
                // |w| <= 2*10^9, so its square fits in Z. A surviving
                // entry has |w| < 10^9 by the positive minor test.
                if(!(e?ed:ne))continue;
                int w=z+e*pivot[t-1];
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
    inverse();
    for(int i=0;i<h;i++)for(int x=1;x<L;x++)
        twice[i][x]=twice[i][x&(x-1)]+2*M[i][low(x)];
    for(int x=0;x<L;x++){
        if(x){
            int i=low(x);
            norm2[x]=norm2[x&(x-1)]+M[i][i]+twice[i][x&(x-1)];
        }
        compatible[x].clear();
        live[x]=true;
        // Min degree: 1+|x|+c >= d. Edge pivot: d+1+|x|+c-2c <= h+2.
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
    // For d<=5 start with the least mask. Otherwise C contains an
    // edge. Choose its lesser endpoint x, then the largest mask
    // adjacent to x, as the first two columns. The other columns
    // can occur in any fixed order. For every remaining y try
    // each permissible adjacency to x. All masks must be distinct.
    vector<Option> opts;
    for(int x=0;x<L;x++)if(live[x]){
        opts.clear();
        for(int y:compatible[x])if(live[y] && (d>5||y>x)){
            int r=distance_num(x,y);
            opts.push_back({y,0,r,{}});
            if(r>2*D)opts.push_back({y,1,r-2*D,{}});
        }
        if(int(opts.size())<d-1)continue;
        if(d>5){
            bool ok=false;
            for(auto &it:opts)if(it.edges&&it.x>x){ok=true;break;}
            if(!ok)continue;
        }
        chosen[0]=x;deg[0]=0;pivot[0]=D;
        extend(1,opts);
    }
}



vector<Graph> small[16];
bool degrees15[16];
// Return all nu<=5 graphs of order m in the orientation given by a
// pair of maximum link size. There can be extra graphs but no omissions.
void run(int m){
    H5=m;
    for(d=m-16;d<=m-1;d++){
        h=m-1-d;L=1<<h;
        int used=0;
        size_t before=reps.size();
        for(const Graph &g:small[h]){
            bool ok=true;
            for(int i=0;i<h;i++){
                B[i]=g.row[i];
                int r=pop(B[i]);
                rlo[i]=max(0,d-r); rhi[i]=min(d,r);
                if(rlo[i]>rhi[i])ok=false;
                // The pair of a nonneighbour and the chosen vertex
                // has a link of size h-r+s in this orientation.
                if(rlo[i]==rhi[i] && h-r+rlo[i]==15 && !degrees15[rlo[i]])ok=false;
            }
            if(!ok)continue;
            // h=0 impossible: it would make the original graph a clique.
            require(h>0 && d<=10,"unexpected inner case");
            Pivot p(g,h,false);
            require(p.rank==h && p.q==4,"inner inertia");
            used++;
            check_B();
        }
        if(d<=10 || used)cout<<"  m="<<m<<" d="<<d<<" bases="<<used
             <<" representatives="<<reps.size()-before<<endl;
    }
}
} // namespace links
namespace outer {
using ll=long long;
const int MAXN=22;
using Matrix=array<array<int,MAXN>,MAXN>;
int h,det[MAXN],bottom,rows[MAXN],perm[MAXN];
Matrix invs[MAXN];

void check(bool ok){if(!ok){cerr<<"error"<<endl;exit(2);}}
int divex(ll n,int d){check(d&&n%d==0&&abs(n/d)<10000000);return n/d;}
// Compute D A^{-1} by integer Gauss-Jordan. Then successively
// eliminate positive diagonal entries from the INVERSE. If the last
// index is removed, the smaller scaled inverse is the Schur complement
// of that index scaled by det[m]/det[n]. Each swap is propagated up.
void init(){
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
   check(det[t]>0&&det[t]<=10000);
   for(int i=0;i<t;i++)for(int j=0;j<t;j++)check(abs(invs[t][i][j])<=10000);
 }
 for(int i=0;i<h;i++)for(int j=0;j<h;j++){
   int w=0;
   for(int k=0;k<h;k++)if(rows[perm[i]]>>perm[k]&1)w+=invs[h][k][j];
   check(w==(i==j?det[h]:0));
 }
}
int prod(int t,int x,int y){
 int s=0;auto &v=invs[t+1][t];
 for(;x;x&=x-1)s+=v[__builtin_ctz(x)];
 for(;y;y&=y-1)s-=v[__builtin_ctz(y)];
 return s;
}

ll edges;
struct Edge{int x,y,r;};
vector<Edge> pairs;
// All ternary differences up to sign. q is the current scaled
// quadratic form. At the bottom it is evaluated directly. Higher
// up the unscaled form can only increase, by a square divided by
// a positive number. Thus q>=0 certifies failure of the pair test.
void rec(int t,int x,int y,int q){

 if(t==bottom){
  q=0;
  for(int i=0;i<t;i++){
   int a=0;
   for(int j=0;j<t;j++)a+=invs[t][i][j]*(((x>>j)&1)-((y>>j)&1));
   q+=a*(((x>>i)&1)-((y>>i)&1));
  }
 }
 if(t>=bottom&&q>=0)return;
 if(t==h){
  pairs.push_back({x,y,-q});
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

int d,L,D;
ll freq[22],totalEdges;
int vals[3][3][128][128];
// Split bitsets into three 7-bit blocks; vals stores inner products
// for each block pair. Return -(x-y)^T (D A^{-1}) (x-y).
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


int need(int x){return max({0,d-1-__builtin_popcount(x),d-1-h+__builtin_popcount(x)});}
struct Option{
 int x,edges,diag,rx;
 int off[15];
};
int deg[15],selected[15],mins[15],piv[15],cm[15],lo[22],hi[22],dep;
long long visits[15];
vector<Option> pool[15];
// Same Gram-matrix search as the inner stage, now with a fixed
// first edge. rx is the scaled diagonal before any elimination.
// Each option carries the exact past pivot entries in off.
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
 for(int i=0;i<h;i++){
  int w=0;for(int j=0;j<t;j++)w+=selected[j]>>i&1;
  if(w+left<lo[i]||w>hi[i])return false;
 }
 if(left==0)return true;
 auto &next=pool[t+1];
 for(int i=0;i<=sz-left;i++){
  auto &a=o[i];int j=i+1;
  if(__builtin_popcount(a.edges)+left-1<need(a.x))continue;
  while(j<sz&&o[j].x==a.x)j++;
  if(sz-j<left-1)continue;
  next.clear();
  for(;j<sz;j++){
   auto &b=o[j];
   int r=dest(a.x,b.x);
   if(r<=0)continue;
   int u=a.rx+b.rx-r;
   check(u%2==0);
   int z=u/2;
   for(int k=1;k<t;k++)z=divex(ll(piv[k])*z-ll(a.off[k])*b.off[k],piv[k-1]);
   for(int e=0;e<2&&r>2*D*e;e++){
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

// The d neighbours contain an edge (alpha<=6), in fact at least
// d-6 edges. Index first endpoints of all admissible edges, then
// generate every possible partner of a first endpoint. For each
// initial edge, impose its order-two minors on every third column.
bool ext(){
 init();D=det[h];
 edges=0;pairs.clear();rec(0,0,0,0);
 vector<int> xs;
 ll ee=0;
 for(auto a:pairs)if(a.r>2*D){
   int mask=L-1-a.x-a.y;
   for(int z=mask;;z=(z-1)&mask){
    int v=a.x|z; // positive side is fixed by first differing coordinate
    if(!flag[v])xs.push_back(v),flag[v]=1;
    ee++;
    if(!z)break;
   }
 }
 if(ee<d-6){for(int x:xs)flag[x]=0;return false;}
 totalEdges+=ee;
 initV();
 for(auto a:pairs){
   int mask=L-1-a.x-a.y;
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
   for(auto v:a){
     int y=v.m;
     if(v.r<=2*D || !((x&((x^y)&-(x^y)))))continue;
     int dy=v.r-2*D;
     auto &opts=pool[2];opts.clear();
     for(auto u:a){
       if(u.m==y)continue;
       int r=dest(u.m,y);
       if(r<=0)continue;
       for(int ax=0;ax<2&&u.r>2*D*ax;ax++)for(int ay=0;ay<2&&r>2*D*ay;ay++){
          int dz=u.r-2*D*ax,yz=r-2*D*ay;
          ll cross=(dy+dz-yz)/2;
          check(dy+dz-yz==2*cross);
          ll num=ll(dy)*dz-cross*cross;
          if(num<=0)continue;
          Option b{u.m,ax+2*ay,divex(num,D),dz,{}};
          b.off[1]=cross;opts.push_back(b);
       }
     }

     if(int(opts.size())<d-2)continue;
     selected[0]=x;selected[1]=y;deg[0]=deg[1]=1;mins[0]=need(x);mins[1]=need(y);piv[0]=D;piv[1]=dy;
     if(extend(2)){success=true;break;}
   }
   if(success)break;
 }
 for(int x:xs){flag[x]=0;nb[x].clear();}
 return success;
}

} // namespace outer

// Apex switching by a diagonal sign matrix, then dropping the apex.
// Multiplying all signs at a vertex does not change triple products.
vector<Graph> orientations(int m){
    vector<Graph> out;
    unordered_multimap<uint64_t,int> seen;
    for(auto &g:links::reps){
        for(int i=0;i<=m;i++){
            Graph a;
            for(int j=0;j<=m;j++)if(i!=j){
                int u=j-(j>i);
                Mask mask=g.row[j]^g.row[i];
                if(mask>>i&1)mask^=(1u<<(m+1))-1;
                a.row[u]=(mask&((1u<<i)-1))|((mask>>(i+1))<<i);
            }
            Labels x(a,m);auto r=seen.equal_range(x.hash);
            bool old=false;
            for(auto it=r.first;it!=r.second;++it){
                auto &u=out[it->second];Labels y(u,m);int map[23];
                if(isomorphic(a,x,u,y,m,0,(1u<<m)-1,map)){old=true;break;}
            }
            if(old)continue;
            Pivot p(a,m,false);
            require(p.rank==m && p.q==5,"outer link inertia");
            seen.emplace(x.hash,out.size());out.push_back(a);
        }
    }
    return out;
}
int main(){
    // Graphs on 20 or 21 vertices with nu<=5 cannot be cliques.
    // Only nonempty links are needed for the inner enumeration.
    vector<Graph> lists(1);
    for(int n=1;n<=16;n++){
        lists=extend(lists,n-1,false);
        cout<<"nu<=4, n="<<n<<" classes="<<lists.size()<<endl;
        if(n==16){require(lists.empty(),"unexpected order 16 graph");break;}
        links::small[n]=lists;
        if(n==15)for(const auto &g:lists)
            for(int i=0;i<n;i++)links::degrees15[size_of(g.row[i])]=true;
    }
    for(int m:{21,20}){
        links::reps.clear();links::dedup.clear();
        links::run(m);
        auto all=orientations(m);
        // Export the full list for independent comparison with the signed classes.
        ofstream ordinary("ordinary"+to_string(m)+".txt");
        for (auto &g:all) {
            for(int i=0;i<m;i++) ordinary<<g.row[i]<<" ";
            ordinary<<endl;
        }
        ordinary.close();require(bool(ordinary),"export failed");
        cout<<"nu<=5, m="<<m<<", reoriented classes="<<all.size()<<endl;
        require(all.size()==(m==21?28u:649u),"unexpected count");
        outer::h=m;outer::L=1<<m;outer::d=28-m;
        fill(outer::freq,outer::freq+22,0);
        int i=0;
        for(const auto &g:all){
            for(int j=0;j<m;j++)outer::rows[j]=g.row[j];
            outer::dep=0;
            require(!outer::ext(),"possible extension survived");
            ++outer::freq[outer::dep];
            if(++i%100==0)cout<<"  tested "<<i<<endl;
        }
        cout<<"  deepest search levels by class (0 through "<<28-m<<"):";
        for(int t=0;t<=28-m;t++)cout<<" "<<outer::freq[t];
        cout<<endl;
    }
    cout<<"Verified: no maximum link of size 20 or 21 at order 29."<<endl;
}
