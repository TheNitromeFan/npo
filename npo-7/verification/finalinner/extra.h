namespace extra {
constexpr int perm[25]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,19,14,15,16,17,18,20,21,22,23,24};
int adj[30], inv[26][25][25], scale[26];
void matrices(const int *g){
   int a[25][50]={},prev=1;
   for(int i=0;i<25;i++){
      adj[i]=0;
      for(int j=0;j<25;j++){
          a[i][j]=bit(g[perm[i]],perm[j]);
          adj[i]|=a[i][j]<<j;
      }
      a[i][25+i]=1;
   }
   for(int i=0;i<25;i++){
      int k=i;while(k<25&&!a[k][i])k++;
      require(k<25,"singular joint graph");if(k!=i)swap(a[k],a[i]);
      int p=a[i][i];
      for(int j=0;j<25;j++)if(j!=i){
         for(int l=0;l<50;l++)if(l!=i)
             a[j][l]=divide(Z(p)*a[j][l]-Z(a[j][i])*a[i][l],prev);
         a[j][i]=0;
      }
      prev=p;
   }
   require(abs(prev)==4,"joint determinant");scale[25]=4;
   for(int i=0;i<25;i++)for(int j=0;j<25;j++)
       inv[25][i][j]=a[i][25+j]*(prev<0?-1:1);
   for(int i=0;i<25;i++)for(int j=0;j<25;j++){
       Z u=0;EACH(k,adj[i])u+=inv[25][k][j];
       require(u==(i==j?4:0),"joint inverse");
   }
   for(int t=24;t>=15;t--){
      auto &m=inv[t+1];
      int v=scale[t]=m[t][t];require(v>0,"missing positive pivot");
      for(int i=0;i<t;i++)for(int j=0;j<t;j++)
         inv[t][i][j]=divide(Z(v)*m[i][j]-Z(m[i][t])*m[t][j],scale[t+1]);
   }
   for(int t=15;t<=25;t++){
      require(scale[t]<=100000,"prefix determinant");
      for(int i=0;i<t;i++)for(int j=0;j<t;j++)require(abs(inv[t][i][j])<=100000,"prefix inverse");
   }
}
bool ranges(int n){
    int left=29-n;
    for(int i=0;i<n;i++){
       int v=pop(adj[i]);
       if(v+left<10||v>18)return false;
       for(int j=0;j<i;j++){
           int w=pop(adj[i]^adj[j]);if(bit(adj[i],j))w=n+1-w;
           if(w+left<10||w>18)return false;
       }
    }
    return true;
}
struct Choice{int x,edges,diag,off[4];};
vector<Choice> options[5];
long long visits4[5],positive,initial;
int piv[5];
void assign(int t){
   visits4[t]++;
   if(t==4){
       for(int i=0;i<29;i++)cout<<adj[i]<<" ";cout<<endl;
       return;
   }
   int n=t+25;
   auto &o=options[t];int size=int(o.size());
   for(int i=0;i<=size-(4-t);i++){
      auto &a=o[i];adj[n]=a.x|(a.edges<<25);
      EACH(j,adj[n])adj[j]|=1<<n;
      if(ranges(n+1)){
         auto &next=options[t+1];next.clear();
         piv[t+1]=a.diag;
         if(t<3)for(int j=i+1;j<size;j++){
            auto &b=o[j];if(a.x==b.x)continue;
            int v=0;EACH(k,a.x)EACH(l,b.x)v-=inv[25][k][l];
            for(int k=0;k<t;k++)v=divide(Z(v)*piv[k+1]-Z(a.off[k])*b.off[k],piv[k]);
            for(int e=0;e<=1;e++){
               int w=v+e*piv[t];
               Z num=Z(a.diag)*b.diag-Z(w)*w;if(num<=0)continue;
               Choice c=b;c.edges|=e<<t;c.off[t]=w;c.diag=divide(num,piv[t]);
               next.push_back(c);
            }
         }
         if(int(next.size())>=3-t)assign(t+1);
      }
      EACH(j,adj[n])adj[j]^=1<<n;
   }
}
void masks(int t,int x,int diag){
    if(diag<=0)return;
    if(t==25){
       positive++;
       adj[25]=x;EACH(j,x)adj[j]|=1<<25;
       if(ranges(26)){initial++;options[0].push_back({x,0,diag,{}});}
       EACH(j,x)adj[j]^=1<<25;
       return;
    }
    int w=0;EACH(i,x)w+=inv[t+1][t][i];
    for(int e=0;e<=1;e++){
        Z num=Z(diag)*scale[t+1]-Z(w)*w;
        if(num>0)masks(t+1,x|(e<<t),divide(num,scale[t]));
        w+=scale[t];
    }
}
void solve(const int *g){
   matrices(g);
   if(!ranges(25))return;
   options[0].clear();
   for(int t=0;t<8192;t++){
      int x=(t&2047)|(3<<11)|((t>>11)<<13);
      int q=0;EACH(i,x)EACH(j,x)q-=inv[15][i][j];
      masks(15,x,q);
   }
   if(options[0].size()>=4){piv[0]=4;assign(0);}
}
void finish(){
   cerr<<"positive "<<positive<<" after range "<<initial<<" extensions";
   for(long long k:visits4)cerr<<" "<<k;cerr<<endl;
   require(visits4[4]==0,"survivor");
}
}
