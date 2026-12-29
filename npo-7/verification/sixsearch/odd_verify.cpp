#include "../six/struct.h"
#include "odd_verify.h"
int main(){
  for(int m:{20,21}){
    ifstream f("S"+to_string(m)+".txt");
    Graph g;long long ct=0;int n=0;
    while(f>>g.row[0]){
      n++;for(int i=1;i<m;i++)f>>g.row[i];
      odd::verify(g,m,ct);
    }
    cerr<<m<<" orientations "<<n<<" cols "<<ct<<endl;
  }
}
