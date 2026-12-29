/*
  GNU C++17 verifier for two small graph censuses and the high-degree case.
  Build: g++ -std=c++17 -O3 verify_high.cpp -o verify_high
  Run:   ./verify_high [--dump]
  The optional flag writes graphs0_4_N.txt in the current directory.
  Each line gives N decimal adjacency row masks, bit 0 for vertex 0.

  q denotes the number of nonpositive eigenvalues, counting multiplicity.
  We enumerate all graphs G with q(G) <= 4, then all X with q(K1 join X) <= 5.
  We rule out a 22-vertex graph H with q(H) <= 5, minimum degree >= 11.
  The only graph theoretic pruning besides interlacing and degrees is the
  edge pivot inequality in check_high(), explained there.
*/
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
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
    bool independent(int need, Mask left) const {
        if (need == 0) return true;
        while (size_of(left) >= need) {
            int x = __builtin_ctz(left);
            left &= left-1;
            if (independent(need-1, left & ~row[x])) return true;
        }
        return false;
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

void census(bool cone, bool dump) {
    cout << (cone ? "Cones, q <= 5 (n excludes the cone vertex)" : "Graphs, q <= 4") << endl;
    vector<Graph> graphs(1);
    for (int n=1; n<=order-1; ++n) {
        graphs=extend(graphs,n-1,cone);
        cout << "n " << n << ", classes " << graphs.size();
        if (!cone) {
            int small=0;
            for (const auto& g:graphs) small+=!g.independent(4,(1u<<n)-1);
            cout << ", alpha <= 3: " << small;
        }
        cout << endl;
        if (graphs.empty()) {
            require(n==(cone?17:16), "unexpected census endpoint");
            return;
        }
        if (cone && n>=min_degree) check_high(graphs,n);
        if (!cone && dump) {
            ofstream f("graphs0_4_"+to_string(n)+".txt");
            for (const auto& g:graphs) {
                for (int i=0; i<n; ++i) f << g.row[i] << " ";
                f << '\n';
            }
            f.close();
            require(bool(f), "could not write graph file");
        }
    }
    require(false, "census did not terminate");
}

int main(int argc, char** argv) {
    require(argc==1 || (argc==2 && string(argv[1])=="--dump"), "usage: verify_high [--dump]");
    census(false,argc==2);
    census(true,false);
    cout << "Verified: no order-22 graph with q <= 5 and minimum degree >= 11." << endl;
}
