#include "../six/struct.h"
// Remove switching-equivalent lifted forms. For an m-vertex graph
// G add one isolated vertex m and switch to isolate each vertex i.
// A prior representative is hit iff one such orientation is isomorphic.
int main(int argc,char**argv){
  int m=atoi(argv[1]);
  vector<Graph> reps;
  unordered_multimap<uint64_t,int> seen;
  ofstream out(argv[2]);
  int all=0;
  for(int arg=3;arg<argc;arg++){
    ifstream f(argv[arg]);require(bool(f),"missing input");
    Graph g; int src=0;
    while(f>>g.row[0]){
      for(int i=1;i<m;i++)require(bool(f>>g.row[i]),"bad input");
      ++all;++src;bool hit=false;
      for(int i=m;i>=0&&!hit;i--){
        Graph a;
        for(int j=0;j<=m;j++)if(i!=j){
           Mask z=g.row[j]^g.row[i];
           if((z>>i)&1)z^=(1u<<(m+1))-1;
           a.row[j-(j>i)]=(z&((1u<<i)-1))|((z>>(i+1))<<i);
        }
        Labels x(a,m);auto range=seen.equal_range(x.hash);
        for(auto j=range.first;j!=range.second&&!hit;j++){
           int image[M];
           auto &h=reps[j->second];Labels y(h,m);
           hit=isomorphic(a,x,h,y,m,0,(1u<<m)-1,image);
        }
      }
      if(hit)continue;
      Labels x(g,m);
      seen.emplace(x.hash,reps.size());
      reps.push_back(g);
      for(int i=0;i<m;i++)out<<g.row[i]<<" ";
      out<<"\n";
    }
    cerr<<argv[arg]<<" "<<src<<" cumulative "<<all<<" switching reps "<<reps.size()<<" t="<<clock()*.001<<endl;
  }
}
