#include <bits/stdc++.h>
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

