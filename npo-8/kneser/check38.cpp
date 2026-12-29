// Exact exclusion for induced 24-vertex subgraphs of KG(8,2).
// Build with g++ -std=c++17 -O3 -march=native check38.cpp -o check38
// No input files. See README.md for the mathematics and coverage proof.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>
using namespace std;

using Int = int64_t;
using Mask = uint32_t;
constexpr int none = 1 << 30;
constexpr int order = 38;
constexpr int pairs8 = 28;
static_assert(numeric_limits<int>::digits >= 31);
#define require(c) do { if (!(c)) { \
    cerr << "Check failed on line " << __LINE__ << ": " << #c << '\n'; \
    exit(1); } } while (false)

int narrow(Int x) {
    require(-none < x && x < none);
    return static_cast<int>(x);
}
constexpr Mask bit(int i) { return Mask(1) << i; }
int lowest(Mask w) { return __builtin_ctz(w); }   // called only on nonzero w

// Index ij, i > j, by i(i-1)/2 + j. The mask of a column stores the
// original 28 labels. Bits at deleted labels are always zero.
int edge[8][8], lo[pairs8], hi[pairs8];
Mask stars[8];
using Perm = array<int,8>;
constexpr Perm identity = {0,1,2,3,4,5,6,7};
void init() {
    for (int i=1, t=0; i<8; ++i) for (int j=0; j<i; ++j, ++t) {
        lo[t]=j; hi[t]=i; edge[i][j]=edge[j][i]=t;
        stars[i]|=bit(t); stars[j]|=bit(t);
    }
}
Mask image(Mask x, const Perm& p) {
    Mask y=0;
    for (; x; x&=x-1) {
        int i=lowest(x);
        y|=bit(edge[p[lo[i]]][p[hi[i]]]);
    }
    return y;
}
vector<Mask> representatives(int k) {
    set<Mask> seen;
    vector<Mask> out;
    auto visit=[&](auto&& self,int i,int remaining,Mask x)->void {
        if (remaining==0) {
            if (seen.count(x)) return;
            out.push_back(x);
            Perm p=identity;
            do { seen.insert(image(x,p)); }
            while (next_permutation(p.begin(),p.end()));
            return;
        }
        for (int j=i; j<=pairs8-remaining; ++j)
            self(self,j+1,remaining-1,x|bit(j));
    };
    visit(visit,0,k,0);
    constexpr size_t counts[]={1,28,378,3276,20475};
    constexpr size_t orbits[]={1,1,2,5,11};
    require(seen.size()==counts[k] && out.size()==orbits[k]);
    return out;
}

// T = |det A| A^{-1}, with zeros in the deleted rows and columns.
using Matrix = array<array<int,pairs8>,pairs8>;
Matrix T;
int detA, sizeA, labels[pairs8];
Mask neighbors(int i) {
    return (bit(28)-1) & ~stars[lo[i]] & ~stars[hi[i]];
}
int pivotEntry(Int old, Int pivot, Int left, Int right, Int den) {
    Int num=old*pivot-left*right;
    require(den>0 && num%den==0);
    return narrow(num/den);
}
void prepare(Mask deleted) {
    // det KG(8,2) = -15*5^7. Its inverse is I - U^t U/5 + J/15.
    detA=1171875;
    sizeA=0;
    for (int i=0;i<28;i++) {
        if (!(deleted&bit(i))) labels[sizeA++]=i;
        for (int j=0;j<28;j++) {
            int common=(lo[i]==lo[j])+(lo[i]==hi[j])+(hi[i]==lo[j])+(hi[i]==hi[j]);
            T[i][j]=(detA/15)*(15*(i==j)-3*common+1);
        }
    }
    for (Mask w=deleted;w;w&=w-1) {
        int h=lowest(w), d=T[h][h];
        require(d>0);    // deletion removes one positive direction
        Matrix M{};
        for (int i=0;i<28;i++) for (int j=0;j<28;j++)
            M[i][j]=pivotEntry(T[i][j],d,T[i][h],T[h][j],detA);
        T=M; detA=d;
    }
    Int largest=0;
    for (int i=0;i<28;i++) for (int j=0;j<28;j++) {
        Int a=0;
        for (Mask w=neighbors(i);w;w&=w-1) a+=T[lowest(w)][j];
        if (!(deleted&bit(i))) require(a==(i==j ? detA : 0));
        largest=max(largest,abs(Int(T[i][j])));
    }
    require(28*28*largest+detA<none);
}

struct Column {
    Mask mask;
    int diagonal;     // -x^t T x
    int tx[pairs8];
};
vector<Column> columns;
// q = x^t T x for the already chosen bits, g = T x on undecided bits.
// Try each bit both ways. An external vertex needs q < 0.
void generate(int count, Mask x, int q, const int* g) {
    if (count==0) {
        if (q<0) {
            Column c{};
            c.mask=x; c.diagonal=-q;
            for (int j=0;j<sizeA;j++) {
                int i=labels[j];
                for (Mask w=x;w;w&=w-1) c.tx[i]+=T[i][lowest(w)];
            }
            columns.push_back(c);
        }
        return;
    }
    generate(count-1,x,q,g);
    int h=labels[count-1], next[pairs8];
    for (int j=0;j<count-1;j++) {
        int i=labels[j]; next[i]=g[i]+T[i][h];
    }
    generate(count-1,x|bit(h),q+2*g[h]+T[h][h],next);
}
int dot(const Column& a,const Column& b) {
    int r=0;
    for (Mask w=a.mask;w;w&=w-1) r+=b.tx[lowest(w)];
    return r;
}

// The two entries correspond to the possible edge bits between two
// pending exterior vertices. An entry 'none' is a rejected choice.
struct Pair { int a,b; };
Pair admissible(int a, int b, Int prod) {
    bool ok1=Int(a)*a<prod;
    bool ok2=b!=none && Int(b)*b<prod;
    if (ok1) return {a,ok2?b:none};
    return {ok2?b:none,none};
}
struct Option {
    int id;           // index in columns
    int diag;         // scaled diagonal after the chosen pivots
    int cross;        // previous entry against the most recent pivot
    int parent;       // position in the previous list
};
struct Layer {
    vector<Option> list;
    vector<Pair> links;
    Pair& at(int i,int j) { return links[i*(i-1)/2+j]; }  // i>j
    void resize() {
        require(list.size()<30000);
        int n=int(list.size());
        links.resize(n*(n-1)/2);
    }
};
Layer layers[16];
vector<bool> first;
int need;
array<uint64_t,16> calls;
void search(int depth, int den) {
    ++calls[depth];
    require(depth<need); // a full selection would refute the exclusion
    auto& cur=layers[depth];
    auto& sub=layers[depth+1];
    int n=int(cur.list.size()), want=need-depth;
    vector<int> head(want,-1),next(n,-1);
    int colors=0;
    for (int i=n-1;i>=0;--i) {
        // Greedily color the suffix by independent sets. Once want
        // colors are used, stop coloring and search all longer suffixes.
        if (colors<want) {
            int c=0;
            for (;c<colors;c++) {
                int j=head[c];
                while (j!=-1 && cur.at(j,i).a==none) j=next[j];
                if (j==-1) break;
            }
            next[i]=head[c]; head[c]=i;
            if (c==colors) colors++;
            if (colors<want) continue;
        }
        if (depth==0 && !first[i]) continue;
        int pivot=cur.list[i].diag;
        require(pivot>0);
        if (want==1) {
            cerr << "A full selection survived the tests.\n";
            exit(1);
        }
        sub.list.clear();
        int count=0,prev=-1;
        for (int j=i+1;j<n;j++) {
            auto edgeChoices=cur.at(j,i);
            if (edgeChoices.a==none) continue;
            if (cur.list[j].id!=prev) { prev=cur.list[j].id; count++; }
            for (int u:{edgeChoices.a,edgeChoices.b}) if (u!=none) {
                int diag=pivotEntry(cur.list[j].diag,pivot,u,u,den);
                require(diag>0);
                sub.list.push_back({cur.list[j].id,diag,u,j});
            }
        }
        if (count<want-1) continue;
        sub.resize();
        for (int j=1;j<int(sub.list.size());j++) {
            const auto& x=sub.list[j];
            for (int t=0;t<j;t++) {
                const auto& y=sub.list[t];
                auto& slot=sub.at(j,t);
                if (x.id==y.id) { slot={none,none}; continue; }
                auto g=cur.at(x.parent,y.parent);
                if (g.a==none) { slot={none,none}; continue; }
                int a=pivotEntry(g.a,pivot,x.cross,y.cross,den);
                int b=g.b==none?none:pivotEntry(g.b,pivot,x.cross,y.cross,den);
                slot=admissible(a,b,Int(x.diag)*y.diag);
            }
        }
        search(depth+1,pivot);
    }
}

void checkCore(int k, Mask deleted) {
    prepare(deleted);
    need=order-sizeA;
    require(need==10+k && !((need<10)||(need>14)));
    columns.clear();
    int zero[pairs8]={};
    generate(sizeA,0,0,zero);
    sort(columns.begin(),columns.end(),[](const Column& a,const Column& b){
        return tie(a.diagonal,a.mask)<tie(b.diagonal,b.mask);
    });

    // A column restoring any deleted pair would give a larger
    // induced Kneser core, handled at k-1.
    set<Mask> restores;
    for (Mask w=deleted;w;w&=w-1)
        restores.insert(neighbors(lowest(w)) & ~deleted);
    auto& root=layers[0];
    root.list.clear();
    for (int i=0;i<int(columns.size());i++) {
        const auto& c=columns[i];
        if (!restores.count(c.mask)) root.list.push_back({i,c.diagonal,0,i});
    }
    require(columns.size()-root.list.size()==size_t(k));
    root.resize();
    int n=int(root.list.size());
    first.assign(n,true);
    Perm p=identity;
    do {
        if (image(deleted,p)!=deleted) continue;
        for (int i=0;i<n;i++) if (first[i]) {
            Mask x=columns[root.list[i].id].mask;
            if (image(x,p)<x) first[i]=false;
        }
    } while (next_permutation(p.begin(),p.end()));

    for (int i=1;i<n;i++) for (int j=0;j<i;j++) {
        const auto& a=root.list[i];
        const auto& b=root.list[j];
        int g=-dot(columns[a.id],columns[b.id]);
        root.at(i,j)=admissible(g,g+detA,Int(a.diag)*b.diag);
    }
    calls.fill(0);
    search(0,detA);
    cout << k << ' ' << deleted << ' ' << detA << ' ' << columns.size()
         << ' ' << count(first.begin(),first.end(),true) << "   ";
    for (int i=0;i<need;i++) cout << ' ' << calls[i];
    cout << endl;
}
int main() {
    init();
    cout << "deleted mask abs_det positive_columns first_orbits    calls_by_depth" << endl;
    for (int k=0;k<=4;k++) {
        for (Mask r:representatives(k)) checkCore(k,r);
        cout << "Excluded all cases with " << k << " deletions." << endl;
    }
    cout << "Verified the order-38 exclusion for every 24-vertex induced core of KG(8,2)." << endl;
}
