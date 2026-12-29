using ll=long long;
ll counts5[10];
void report5(){cerr<<"counts";for(int i=0;i<10;i++)cerr<<" "<<counts5[i];cerr<<endl;}
struct Mat{int p[5],q[5];};
void enumer(const Arm &a,const Arm &b,vector<Mat>& out,int p[5][2],Mat &m,int i){
   if(i==5){
      counts5[3]++;
      fill(m.q,m.q+5,0);
      for(int k=0;k<5;k++)EACH(j,m.p[k])m.q[j]|=1<<k;
      for(int k=0;k<5;k++){
         int w=pop(b.x[k]),c=pop(b.e[k]),u=pop(m.q[k]);
         int r=min(w+c-4,12-w-c);
         if(2*u+r<6+c-w||2*u-r>14+c-w)return;
      }
      counts5[4]++;
      out.push_back(m);
      return;
   }
   for(int z=0;z<2;z++)if(p[i][z]>=0){
      int u=pop(p[i][z]),w=pop(a.x[i]),c=pop(a.e[i]);
      int r=min(w+c-4,12-w-c);
      if(2*u+r<6+c-w||2*u-r>14+c-w)continue;
      m.p[i]=p[i][z];enumer(a,b,out,p,m,i+1);
   }
}
vector<Mat> matrices(const Arm &a,const Arm &b){
  counts5[0]++;
  int z[5][5]={};
  for(int i=1;i<5;i++){
      for(int j=1;j<5;j++){
         int s=0;
         EACH(u,b.x[j]^b.x[0])s+=bit(b.x[j],u)?a.m[i][u]:-a.m[i][u];
         require(s%4==0,"integrality");
         z[i][j]=s/4;
      }
      for(int k=0;k<i;k++){
         int lo=0,hi=0;
         for(int j=1;j<5;j++){int t=z[i][j]-z[k][j];lo=min(lo,t);hi=max(hi,t);}
         if(hi-lo>2)return {};
      }
  }
  counts5[1]++;
  vector<Mat> out;
  for(int x0=0;x0<32;x0++){
     int p[5][2];Mat m;
     p[0][0]=x0;p[0][1]=-1;
     bool ok=true;
     for(int i=1;i<5;i++){
        int lo=1,hi=0;
        for(int j=0;j<5;j++){int s=bit(x0,j)+z[i][j];lo=min(lo,s);hi=max(hi,s);}
        if(hi-lo>1){ok=false;break;}
        int mask=0;for(int j=0;j<5;j++)if(bit(x0,j)+z[i][j]>lo)mask|=1<<j;
        p[i][0]=mask;p[i][1]=lo==hi?31:-1;
     }
     if(ok){counts5[2]++;enumer(a,b,out,p,m,0);}
  }
  return out;
}
bool rowpass(const Arm &a,const int *u,const int *v){
   for(int i=0;i<5;i++){
       int w=pop(a.x[i]),d=pop(a.e[i]),s=pop(u[i]),t=pop(v[i]);
       if(abs(s-t)>min(w+d-4,12-w-d)||s+t<6+d-w||s+t>14+d-w)return false;
   }
   return true;
}
void triangle(const Arm &a,const Arm &b,const Arm &c,const vector<Mat> &ab,const vector<Mat>& ac,const vector<Mat>& bc){
   counts5[5]++;
   for(int i=0;i<12;i++){
      int x=pop(a.w[i]),y=pop(b.w[i]),z=pop(c.w[i]);
      int m=pop(B[i])+x+y+z+5;
      if(m-2*max({x,y,z})<10||m-2*min({x,y,z})>18)return;
   }
   counts5[6]++;
   for(auto &X:ab)for(auto &Y:ac)if(rowpass(a,X.p,Y.p))for(auto &Z:bc)if(rowpass(b,X.q,Z.p)&&rowpass(c,Y.q,Z.q)){
       counts5[7]++;
       int g[30]={};
       for(int i=0;i<12;i++)g[i]=B[i]|(a.w[i]<<15)|(b.w[i]<<20)|(c.w[i]<<25);
       g[12]=31<<15;g[13]=31<<20;g[14]=31<<25;
       for(int i=0;i<5;i++){
          g[15+i]=a.x[i]|(1<<12)|(a.e[i]<<15)|(X.p[i]<<20)|(Y.p[i]<<25);
          g[20+i]=b.x[i]|(1<<13)|(X.q[i]<<15)|(b.e[i]<<20)|(Z.p[i]<<25);
          g[25+i]=c.x[i]|(1<<14)|(Y.q[i]<<15)|(Z.q[i]<<20)|(c.e[i]<<25);
       }
       bool ok=true;
       for(int i=0;i<30&&ok;i++)for(int j=0;j<i;j++){
          int w=pop(g[i]^g[j]);if(bit(g[i],j))w=30-w;
          if(w<10||w>18){ok=false;break;}
       }
       if(ok){
         counts5[8]++;
         for(int i=0;i<30;i++)cout<<g[i]<<" ";cout<<endl;
       }
   }
}
void couple5(vector<Arm>& v){
   vector<map<int,vector<Mat>>> nb(v.size());
   for(int i=0;i<(int)v.size();i++){
      for(int j=0;j<=i;j++){
          auto x=matrices(v[i],v[j]);
          if(!x.empty())nb[i][j]=move(x);
      }
      for(auto &[j,x]:nb[i])for(auto &[k,z]:nb[j]){
          auto it=nb[i].find(k);if(it==nb[i].end())continue;
          triangle(v[i],v[j],v[k],x,it->second,z);
      }
   }
}
