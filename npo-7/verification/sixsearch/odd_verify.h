// For a signed odd link of order m+1, with m=20 or 21, take an
// arbitrary apex and normalize at it. The other coordinates form
// the ordinary graph G of order m. T is the signed lift of G.
// A sign column normalized to +1 at the apex corresponds to mask s
// via chi_s = (1, 1-2s). D chi_s^T T^{-1} chi_t = D - 2 s^T B t,
// where D=|det(A_G)| and B=D A_G^{-1}.
namespace odd {
void verify(const Graph& g, int m, long long& count) {
    Pivot p(g,m,false);
    require(p.rank==m && p.q==5,"bad signed odd link");
    Matrix B;
    // Recover the scaled inverse by elimination of borders. Unlike
    // Pivot::inverse on a cone, the last vertex here is ordinary.
    Z D=p.den>0 ? p.den : sub(0,p.den);
    for(int i=0;i<m;++i)for(int j=0;j<m;++j){
        Z r=0, prev=1;
        for(int k=0;k<m;++k){
            r=step(r,p.a[k][k],p.b[k][i],p.b[k][j],prev);
            prev=p.a[k][k];
        }
        B[i][j]=p.den>0 ? sub(0,r) : r;
    }
    for(int i=0;i<m;++i)for(int j=0;j<m;++j){
        Z sum=0;
        EACH(k,g.row[i])sum=add(sum,B[k][j]);
        require(sum==(i==j?D:0),"bad odd inverse");
    }
    vector<pair<Mask,Z>> candidates;
    // Column 0 of T corresponds to the empty mask. The other
    // columns are exactly the rows of G. Leave all of them out.
    vector<Z> diag(1u<<m);
    diag[0]=D;
    for(Mask s=1;s<(1u<<m);++s){
        int k=__builtin_ctz(s);
        Mask t=s&(s-1);
        Z z=B[k][k];
        EACH(j,t)z=add(z,mul(2,B[k][j]));
        diag[s]=sub(diag[t],mul(2,z));
        if(diag[s]<=0)continue;
        bool column=false;
        for(int i=0;i<m;++i)if(s==g.row[i])column=true;
        if(column)continue;
        for(auto item:candidates){
            Z cross=D;
            EACH(i,s) EACH(j,item.first) cross=sub(cross,mul(2,B[i][j]));
            require(mul(cross,cross)>=mul(diag[s],item.second),
                "positive definite column pair found");
        }
        candidates.push_back({s,diag[s]});
    }
    count+=candidates.size();
}
}
