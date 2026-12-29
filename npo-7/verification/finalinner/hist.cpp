#include "../six/struct.h"
Graph read_graph(const string &row){
    istringstream fields(row);
    Graph g;
    for(int i=0;i<18;i++)require(bool(fields>>g.row[i]),"invalid row");
    for(int i=0;i<18;i++){
       require(!(g.row[i]>>18)&&!((g.row[i]>>i)&1),"diagonal");
       for(int j=0;j<i;j++)require(((g.row[i]>>j)&1)==((g.row[j]>>i)&1),"asymmetry");
    }
    return g;
}
int main(){
 map<int,int> hist[7];
 for(int s=2;s<=6;s++){
    bool large=s>2&&s<6;
    string file=(large?"G"+to_string(s)+"_min8_0.txt":"../closeinner/S18_"+to_string(s)+".txt");
    ifstream f(file),f16("G"+to_string(s)+"_min16_0.txt");
    require(bool(f),"missing file");
    string row;int n=0,n16=0;
    while(getline(f,row)){
       Graph g=read_graph(row);
       Pivot p(g,18,false);require(p.q==5&&p.rank==18,"wrong inertia");
       int D=abs(p.den);
       require(D>0&&(D%4==0||D%4==1)&&(!large||D>=8),"determinant");
       if(large&&D>=16){
           string same;require(bool(getline(f16,same))&&row==same,"subset mismatch");++n16;
       }
       int bottom=19;
       for(int i=0;i<19;i++)for(int j=0;j<i;j++){
          int k=size_of(g.row[i]^g.row[j]);
          bottom=min(bottom,((g.row[i]>>j)&1)?19-k:k);
       }
       require(bottom==s,"wrong signed minimum");
       ++hist[s][D];++n;
    }
    if(large)require(!getline(f16,row),"extra high reps");
    cout<<"s="<<s<<" count="<<n<<" high="<<n16<<endl;
 }
 cout<<"D s2 s3 s4 s5 s6 total"<<endl;
 for(int i=1;i<=297;i++){
    int total=0;for(int s=2;s<=6;s++)total+=hist[s][i];
    if(total){
       cout<<i;
       for(int s=2;s<=6;s++)cout<<" "<<hist[s][i];
       cout<<" "<<total<<endl;
    }
 }
}
