using ll=long long;
ll ct[12];
void report(){cerr<<"counts";for(int i=0;i<12;i++)cerr<<" "<<ct[i];cerr<<endl;}
bool ranged(int x){return 10<=x&&x<=18;}
bool arm_row(const Arm& a,int i,int cross){
    int w=pop(a.x[i]),e=pop(a.e[i]);bool hard=a.hard[12+i];
    for(int t=0;t<=4;t++){
        int p=1+w+e+cross+t;
        if(!ranged(p)||!ranged(19-w+e-cross+t)||!ranged(11+w+e-cross-t))continue;
        if(hard&&p!=11)continue;
        return true;
    }
    return false;
}
void matrix(const Arm& a,const Arm& b,int *x){
    ct[5]++;
    int y[6]={};
    for(int i=0;i<6;i++)EACH(j,x[i])y[j]|=1<<i;
    for(int i=0;i<6;i++)if(!arm_row(b,i,pop(y[i])))return;
    ct[6]++;
    int g[25]={};
    for(int i=0;i<11;i++)g[i]=B[i]|(a.w[i]<<13)|(b.w[i]<<19);
    g[11]=63<<13;g[12]=63<<19;
    for(int i=0;i<6;i++){
       g[13+i]=a.x[i]|(1<<11)|(a.e[i]<<13)|(x[i]<<19);
       g[19+i]=b.x[i]|(1<<12)|(b.e[i]<<19)|(y[i]<<13);
    }
    for(int i=0;i<25;i++)for(int j=0;j<i;j++){
        int v=pop(g[i]^g[j]);if(bit(g[i],j))v=26-v;
        if(v<6||v>18)return;
    }
    ct[7]++;extra::solve(g);
}
void assign_rows(const Arm& a,const Arm& b,int *x,int pat[6][2],int i){
    if(i==6){matrix(a,b,x);return;}
    for(int k=0;k<2;k++){
       int y=pat[i][k];if(y<0||!arm_row(a,i,pop(y)))continue;
       x[i]=y;assign_rows(a,b,x,pat,i+1);
    }
}
void join(const Arm& a,const Arm& b){
    ct[0]++;
    for(int i=0;i<11;i++){
       int k=pop(B[i]),s=pop(a.w[i]),t=pop(b.w[i]);
       int lo=max({0,10-k-s-t,k-8+abs(s-t)}),hi=min({4,18-k-s-t,k-abs(s-t)});
       if(lo>hi)return;
       if((a.hard[i]||b.hard[i])&&(11-k-s-t<lo||11-k-s-t>hi))return;
    }
    ct[1]++;
    int z[6][6]={};
    for(int i=1;i<6;i++){
       for(int j=1;j<6;j++){
          int s=0;
          EACH(u,b.x[j]^b.x[0])s+=bit(b.x[j],u)?a.m[i][u]:-a.m[i][u];
          require(s%4==0,"integrality");
          z[i][j]=s/4;
       }
       for(int k=0;k<i;k++){
          int lo=0,hi=0;
          for(int j=1;j<6;j++){int t=z[i][j]-z[k][j];lo=min(lo,t);hi=max(hi,t);}
          if(hi-lo>2)return;
       }
    }
    ct[2]++;
    for(int x0=0;x0<64;x0++){
       if(!arm_row(a,0,pop(x0)))continue;
       int pat[6][2],x[6]={x0};
       bool ok=true;
       for(int i=1;i<6;i++){
          int lo=1,hi=0,v=0;
          for(int j=0;j<6;j++){int t=z[i][j]+bit(x0,j);lo=min(lo,t);hi=max(hi,t);if(t>0)v|=1<<j;}
          if(hi-lo>1){ok=false;break;}
          int mask=0;
          for(int j=0;j<6;j++)if(z[i][j]+bit(x0,j)>lo)mask|=1<<j;
          pat[i][0]=mask;pat[i][1]=(hi==lo?63:-1);
       }
       if(ok){ct[3]++;assign_rows(a,b,x,pat,1);}
    }
}
