/*
   Exact verification of NPO(6) = 22, equivalently f(5) = 21.
   Build with GNU C++17:  g++ -std=c++17 -O3 verify.cpp -o verify
   Run: ./verify
   No input files or third-party libraries. A failed test exits with code 1.
   q is the number of nonpositive eigenvalues, including zeros.

   (1) Graph census, exact inertia and isomorphism routines.
   (2) High minimum degree: pivot on the cone over a neighbourhood.
   (3) Low minimum degree: pivot on the nonneighbours and an incident edge.
   (4) Run both searches, then verify the W(6) lower bound.
*/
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
constexpr int M = 23, order = 22, min_degree = 11;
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

// Choose a maximum-degree vertex v, with d neighbours X and h nonneighbours.
// A is the cone on X. Once q(A)=5 and A is nonsingular, the Schur
// complement of A must be positive definite. Each nonneighbour contributes
// a binary column u on X, with a final zero on v. Its scaled diagonal is
// -u^T B u. Two identical columns can never occur by positive definiteness
// on their difference. For each pair, retain the possible adjacency bits
// that pass the strict order-two principal minor test.
struct Column {
    Mask mask;
    int weight;
    Z diag, prod[M]={};
};
struct Search {
    int d, h, need[M], room[M], chosen[M], total_need=0;
    vector<Column> cols;
    vector<vector<unsigned char>> adj;
    vector<int> pool[M];
    explicit Search(int degree) : d(degree), h(order-1-d) {}

    // Find h mutually compatible columns. Remaining degree ranges on X
    // are maintained by need and room. For already chosen columns we use
    // only the necessary bounds from possible and forced edges.
    bool clique(int level) {
        int left=h-level;
        if (!left) return true;
        auto& L=pool[level];
        if ((int)L.size()<left) return false;
        Mask must=0, avoid=0;
        for (int i=0; i<d; ++i) {
            if (need[i]>left || room[i]<0) return false;
            if (need[i]==left) must|=1u<<i;
            if (room[i]==0) avoid|=1u<<i;
        }
        for (int j=(int)L.size()-1; j>=left-1; --j) {
            int x=L[j];
            auto& u=cols[x];
            // The pool is sorted by weight. All other choices come earlier.
            if (left*u.weight<total_need) break;
            if ((u.mask&must)!=must || (u.mask&avoid)) continue;
            chosen[level]=x;
            bool ok=true;
            for (int i=0; i<=level; ++i) {
                int y=chosen[i], lo=cols[y].weight, hi=lo+left-1;
                for (int k=0; k<=level; ++k) if (k!=i) {
                    int a=adj[y][chosen[k]];
                    lo+=a==2;
                    hi+=a>=2;
                }
                if (lo>d || hi<min_degree) { ok=false; break; }
            }
            if (!ok) continue;
            auto& next=pool[level+1];
            next.clear();
            for (int i=0; i<j; ++i) if (adj[x][L[i]]) next.push_back(L[i]);
            if ((int)next.size()<left-1) continue;
            EACH(i,u.mask) { --need[i]; --room[i]; }
            total_need-=u.weight;
            if (clique(level+1)) return true;
            total_need+=u.weight;
            EACH(i,u.mask) { ++need[i]; ++room[i]; }
        }
        return false;
    }
    bool possible(const Graph& g) {
        Pivot p(g,d,true);
        require(p.rank==d+1 && p.q==5, "unexpected cone rank or inertia");
        Matrix B;
        Z D=p.inverse(g,B);
        for (int i=0; i<d; ++i) {
            need[i]=min_degree-1-size_of(g.row[i]);
            room[i]=d-1-size_of(g.row[i]);
            total_need+=need[i];
        }
        for (Mask s=0; s<(1u<<d); ++s) {
            if (size_of(s)+h-1<min_degree) continue;
            Z v=0;
            EACH(i,s) EACH(j,s) v=add(v,B[i][j]);
            if (v>=0) continue;
            Column u{s,size_of(s),sub(0,v)};
            for (int i=0; i<d; ++i) EACH(j,s) u.prod[i]=add(u.prod[i],B[i][j]);
            cols.push_back(u);
        }
        sort(cols.begin(),cols.end(),[](auto& a,auto& b){ return a.weight<b.weight; });
        int count=(int)cols.size();
        if (count<h) return false;
        adj.assign(count,vector<unsigned char>(count));
        for (int i=0; i<count; ++i) {
            pool[0].push_back(i);
            for (int j=0; j<i; ++j) {
                Z z=0;
                EACH(k,cols[j].mask) z=add(z,cols[i].prod[k]);
                Z limit=mul(cols[i].diag,cols[j].diag), w=sub(D,z);
                int bits=(mul(z,z)<limit)+2*(mul(w,w)<limit);
                adj[i][j]=adj[j][i]=bits;
            }
        }
        return clique(0);
    }
};

void check_high(const vector<Graph>& graphs, int d) {
    // For an edge vx, keep vx and vertices adjacent to precisely one of
    // v and x. Pivot on vx. Between the two exclusive neighbour sets the
    // resulting block is A_cross-J. Negate the coordinates in one set to
    // obtain an adjacency matrix with q <= 4, hence order <= 15 by census.
    // Thus d + deg_H(x) - 2 deg_X(x) - 2 <= 15.
    int tested=0;
    for (const auto& g:graphs) {
        bool viable=true;
        for (int i=0; i<d; ++i)
            if (d+min_degree-2*size_of(g.row[i])-2>15) viable=false;
        if (!viable) continue;
        ++tested;
        Search search(d);
        require(!search.possible(g), "candidate survives the high-degree search");
    }
    cout << "   degree " << d << ", eligible cones " << tested << ", survivors 0" << endl;
}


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
    // hitting u must satisfy d-k <= s <= 15-h+k (duplicate test).
    for(int i=0;i<h;i++){
        int s=0,k=pop(B[i]);
        for(int j=0;j<t;j++)s+=bit(chosen[j],i);
        if(s+left<d-k || s>15-h+k)return;
    }
    require(left>0,"full extension found");
    vector<Option> next;
    for(int i=0;i<=sz-left;i++){
        const Option &a=opts[i];
        if(pop(a.edges)+left-1<need[a.x])continue;
        int start=i+1;
        while(start<sz && opts[start].x==a.x)++start;
        if(sz-start<left-1)continue;
        next.clear();
        for(int j=start;j<sz;j++){
            const Option &b=opts[j];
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
        chosen[t]=a.x; pivot[t]=a.diag; deg[t]=pop(a.edges);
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
        // Min degree: 1+|x|+c >= d. Edge pivot: d+1+|x|+c-2c <= 17.
        need[x]=max({0,d-1-pop(x),d-16+pop(x)});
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
    // Take x to be the least mask in C. For every remaining y try
    // each permissible adjacency to x. All masks must be distinct.
    vector<Option> opts;
    for(int x=0;x<L;x++)if(live[x]){
        opts.clear();
        for(int y:compatible[x])if(live[y] && y>x){
            int r=distance_num(x,y);
            opts.push_back({y,0,r,{}});
            if(r>2*D)opts.push_back({y,1,r-2*D,{}});
        }
        if(int(opts.size())<d-1)continue;
        chosen[0]=x;deg[0]=0;pivot[0]=D;
        extend(1,opts);
    }
}

// The graph of equal adjacencies for v and u in B, retaining v, has
// h-k+s vertices and q<=4. When k=3 this is at least 15, so equality
// holds, s=d-3, and v must have that degree in an order-15 graph.
void check(const vector<Graph>& graphs,int orderB,const bool* deg15){
    h=orderB; d=21-h; L=1<<h;
    fill(visits,visits+12,0);
    int used=0;
    for(const auto& g:graphs){
        int k=h;
        for(int i=0;i<h;i++){
            B[i]=g.row[i];
            k=min(k,pop(B[i]));
        }
        if(k<3 || (k==3 && !deg15[d-3]))continue;
        ++used;
        Pivot p(g,h,false);
        require(p.q==4 && p.rank==h,"unexpected low-degree pivot");
        check_B();
    }
    cout<<"   h "<<h<<", minimum degree "<<d<<", tested "<<used
        <<", nodes at depths 1 through "<<d<<":";
    for(int i=1;i<=d;i++)cout<<" "<<visits[i];
    cout<<endl;
}
} // namespace low

void census(bool cone) {
    vector<Graph> graphs(1), bases[16];
    bool deg15[16]={};
    cout<<(cone ? "Cone census, q <= 5 (size excludes apex)" : "Graph census, q <= 4")<<endl;
    for(int n=1;n<=order-1;++n){
        graphs=extend(graphs,n-1,cone);
        cout<<"   size "<<n<<", classes "<<graphs.size()<<endl;
        if(graphs.empty()){
            require(n==(cone?17:16),"unexpected census endpoint");
            if(!cone){
                cout<<"Degrees at order 15:";
                for(int i=0;i<15;++i)if(deg15[i])cout<<" "<<i;
                cout<<endl<<"Low minimum degree"<<endl;
                for(int h=11;h<=15;h++)low::check(bases[h],h,deg15);
            }
            return;
        }
        if(cone && n>=min_degree)check_high(graphs,n);
        if(!cone && n>=11){
            require(n<=15,"q<=4 graph on 16 vertices");
            bases[n]=graphs;
            if(n==15)for(const auto& g:graphs)
                for(int i=0;i<15;++i)deg15[size_of(g.row[i])]=true;
        }
    }
    require(false,"census did not terminate");
}
void lower_bound(){
    Graph w;
    Mask labels[21];
    int n=0;
    for(int i=0;i<6;i++)labels[n++]=1u<<i;
    for(int i=0;i<6;i++)for(int j=0;j<i;j++)labels[n++]=(1u<<i)|(1u<<j);
    for(int i=0;i<21;i++)for(int j=0;j<i;j++){
        bool meet=(labels[i]&labels[j])!=0;
        if(i<6 || (j<6 ? meet : !meet)){
            w.row[i]|=1u<<j;
            w.row[j]|=1u<<i;
        }
    }
    Pivot p(w,21,false);
    require(p.q==5 && p.rank==21,"W(6) failed");
    cout<<"W(6): 16 positive, 5 negative, 0 zero."<<endl;
}
int main(){
    census(false);
    census(true);
    lower_bound();
    cout<<"Verified: NPO(6) = 22 and f(5) = 21."<<endl;
}
