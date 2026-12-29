#include "../six/struct.h"
int main(int argc,char**argv){
 string directory=(argc>1?argv[1]:"../local/");
 for(int s=3;s<=10;s++){
   int h=18-s,total=0,kept=0;
   ifstream in(directory+"graphs0_4_"+to_string(h)+".txt");
   require(bool(in),"missing small census");
   Graph g;
   while(in>>g.row[0]){
      for(int i=1;i<h;i++)require(bool(in>>g.row[i]),"bad row");
      total++;
      bool ok=true;
      for(int i=0;i<h;i++){
         int k=size_of(g.row[i]),lo=max(0,s-k),hi=min(s,k);
         if(lo>hi)ok=false;
         if(lo==hi && h-k+lo==15 && lo!=5 && lo!=6 && lo!=8)ok=false;
      }
      if(!ok)continue;
      Pivot p(g,h,false);
      require(p.q==4 && p.rank==h,"unexpected eligible inner inertia");
      kept++;
   }
   cout<<"s="<<s<<" h="<<h<<" total="<<total<<" eligible="<<kept<<" wrong inertia=0"<<endl;
 }
 for(int m=19;m<=21;m++){
   ifstream in("S"+to_string(m)+".txt");require(bool(in),"missing representative list");
   int count=0,hist[24]={};
   Graph g;
   while(in>>g.row[0]){
     for(int i=1;i<m;i++)require(bool(in>>g.row[i]),"bad row");
     Pivot p(g,m,false);require(p.q==5&&p.rank==m,"bad outer inertia");
     int mn=m;
     for(int i=0;i<=m;i++)for(int j=0;j<i;j++){
         int v=size_of(g.row[i]^g.row[j]);
         if(g.row[i]>>j&1)v=m+1-v;
         mn=min(mn,v);
     }
     hist[mn]++;
     count++;
   }
   cout<<"m="<<m<<" signed classes="<<count<<" wrong inertia=0";
   for(int i=0;i<=m;i++)if(hist[i])cout<<" s="<<i<<" count="<<hist[i];
   cout<<endl;
   require(count==(m==19?3000:m==20?54:5),"incorrect number of classes");
   if(m==19)require(hist[3]==174&&hist[4]==1939&&hist[5]==885&&hist[6]==2,"bad partition");
 }
}
