#include "../sixsearch/odd.h"
using Int = __int128_t;
int pop(int x) {return __builtin_popcount(x);}
int bit(int x,int i) {return x>>i&1;}
// n = signed order, d = maximum unbalanced count, a = minimum allowed
// unbalanced count, m = ordinary order of the d-vertex signed link.
constexpr int n=30;
int d, m, b, a, D;
long long classes, masks, both, phis, potential, max_neigh, visits[30],survivals;
int rows[22];
struct Cand {
    int x, q, prod[22];
};
vector<Cand> columns;
int maskdiag[22], factor[22], eliminated[22], bottom, limit;
int finalM[22][22], currentM[22][22], coeff[22][22];
int cross(const Cand& u,const Cand& v) {
    int r=D;
    EACH(i,u.x) r-=2*v.prod[i];
    return r;
}
int inside(int x,int i) {
    int w=pop(x^rows[i]);
    return bit(x,i)?d-w:w;
}
void list_masks(int lev,int x,int q) {
    if(q<=0)return;
    if(lev==m) {
        ++masks;
        for(int i=0;i<d;++i)if(inside(x,i)+b<a)return;
        ++both;
        Cand v={x,q,{}};
        for(int i=0;i<m;++i) EACH(j,x)v.prod[i]+=finalM[i][j];
        require(cross(v,v)==q,"column norm");
        columns.push_back(v);
        return;
    }
    int z=0;
    EACH(i,x)z+=coeff[lev][i];
    int t=maskdiag[lev]; Z w=Z(q)*factor[lev];
    for(int e=0;e<=1;++e) {
        Z v=w-2*Z(z)*z;
        if(v>0){
            require(v%t==0&&v/t<100000000,"mask update");
            list_masks(lev+1,x|(e<<eliminated[lev]),int(v/t));
        }
        z+=t;
    }
}
void make_list(Graph& g) {
    Pivot p(g,m,false);
    require(p.rank==m&&p.q==5,"wrong inertia");
    Matrix M;
    D=p.inverse(g,M);
    require(D>0&&D<=100000,"determinant");
    for(int i=0;i<d;++i)rows[i]=g.row[i];
    for(int i=0;i<m;++i)for(int j=0;j<m;++j){
        require(abs(M[i][j])<=100000,"entry");
        currentM[i][j]=finalM[i][j]=M[i][j];
    }
    int pool=(1<<m)-1, scale=D, size=m;
    while(true) {
        int id=-1,t=0;
        EACH(i,pool)if(currentM[i][i]>t)t=currentM[i][i],id=i;
        if(id<0)break;
        pool^=1<<id;
        --size;
        eliminated[size]=id;
        maskdiag[size]=t;factor[size]=scale;
        EACH(i,pool)coeff[size][i]=currentM[id][i];
        EACH(i,pool)EACH(j,pool){
            Z v=step(currentM[i][j],t,coeff[size][i],coeff[size][j],scale);
            require(abs(v)<=100000,"prefix entry");
            currentM[i][j]=v;
        }
        scale=t;
    }
    columns.clear();
    for(int x=pool;;x=(x-1)&pool){
        int q=scale;
        EACH(i,x)EACH(j,x)q-=2*currentM[i][j];
        list_masks(size,x,q);
        if(!x)break;
    }
}
struct Option {int i,sign,y,prod,low,high;Z diag;};
vector<Option> opts;
vector<vector<int>> ok;
int sel[22],lo[22],now[22];
bool clique(int level,const vector<int>& pool) {
    ++visits[level];
    int left=b-level;
    if(int(pool.size())<left)return false;
    for(int i=0;i<d;++i)if(now[i]+left<lo[i]||now[i]>b-lo[i])return false;
    for(int i=0;i<level;++i){
        int j=sel[i],mn=0,mx=left;
        for(int k=0;k<level;++k)if(i!=k){
            int z=ok[j][sel[k]];mn+=z==2;mx+=z>=2;
        }
        if(mn>opts[j].high||mx<opts[j].low)return false;
    }
    if(!left)return true;
    vector<int> next;
    for(int i=0;i<=int(pool.size())-left;++i){
        int j=sel[level]=pool[i];next.clear();
        for(int k=i+1;k<int(pool.size());++k)if(ok[j][pool[k]])next.push_back(pool[k]);
        EACH(t,opts[j].y)++now[t];
        bool found=clique(level+1,next);
        EACH(t,opts[j].y)--now[t];
        if(found)return true;
    }
    return false;
}
bool check(const Cand& phi){
    for(int i=0;i<d;++i){
        int w=inside(phi.x,i);
        lo[i]=max({0,a-1-w,b+1+w-d});
        if(lo[i]*2>b)return false;
    }
    ++phis;opts.clear();
    for(int i=0;i<int(columns.size());++i){
        const Cand& y=columns[i];
        int w=pop(y.x^phi.x);
        w=min(w,d-w);
        if(2*w<a||a-w>b-1)continue;
        int s=cross(phi,y);
        Z diag=Z(phi.q)*y.q-Z(s)*s;
        if(diag<=0)continue;
        for(int sign:{1,-1}){
            int mask=phi.x^y.x^(sign>0?0:(1<<d)-1);
            opts.push_back({i,sign,mask,s*sign,a-w,w,diag});
        }
    }
    max_neigh=max(max_neigh,(long long)opts.size());
    int r=opts.size();
    if(r<b)return false;
    ++potential;
    ok.assign(r,vector<int>(r));
    vector<int> pool;
    for(int i=0;i<r;++i){
        pool.push_back(i);
        auto &u=opts[i];
        for(int j=0;j<i;++j){
            auto &v=opts[j];
            int w=pop(u.y^v.y);
            Z z=Z(phi.q)*u.sign*v.sign*cross(columns[u.i],columns[v.i])-Z(u.prod)*v.prod;
            Int l=Int(u.diag)*v.diag;
            int bits=0;
            if(w+b-2>=a&&Int(z)*z<l)bits|=1;
            z+=Z(2)*D*phi.q;
            if(w>=2&&w<=d+b-a&&Int(z)*z<l)bits|=2;
            ok[i][j]=ok[j][i]=bits;
        }
    }
    return clique(0,pool);
}

int main(int argc,char** argv){
    d=19;a=10;m=d-1;b=n-2-d;
    ifstream f(argv[1]);require(bool(f),"input");
    int maximum=0;
    Graph g;
    for(int j=0;f>>g.row[0];++j){
        for(int i=1;i<19;++i)require(bool(f>>g.row[i]),"incomplete input");
        for(int skip=0;skip<20;++skip){
            int ids[19],k=0;
            for(int i=0;i<20;++i)if(i!=skip)ids[k++]=i;
            Graph h;
            for(int i=0;i<18;++i)for(int z=0;z<18;++z)
             h.row[i]|=(bit(g.row[ids[i]],ids[z])^bit(g.row[ids[i]],ids[18])^bit(g.row[ids[z]],ids[18]))<<z;
            make_list(h);
            maximum=max(maximum,D);
            ++classes;
            for(const auto &phi:columns)if(check(phi)){
                if(survivals<10)cout<<"candidate "<<j<<" skip "<<skip<<" phi "<<phi.x<<endl;
                survivals++;
                break;
            }
        }
    }
    cout<<"d="<<d<<" a="<<a<<" classes="<<classes<<" positive="<<masks<<" viable="<<both<<" phi="<<phis<<" maxoptions="<<max_neigh<<" potential="<<potential<<" survivors="<<survivals<<" maxdet="<<maximum<<" seconds="<<clock()*0.001<<endl;
    for(int i=0;i<=b;++i)cout<<visits[i]<<" ";cout<<endl;
    return survivals?2:0;
}
