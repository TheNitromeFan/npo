// The prefix recursion and inverse setup are shared with the signed searches.
// Only init, createMasks, setPs and rec are used, with at most 20 coordinates.
#define main unused_entry_point
#include "large/p3.cpp"
#undef main

void measure(const char *name, int signed_n,int expected,bool table) {
    ifstream f(name);
    h=signed_n; L=1<<h; d=29-h;
    check(bool(f));
    fill(rows,rows+MAXN,0);
    size_t max_trits=0; ll max_strong=0;
    int checked=0;
    while(f>>rows[0]){
        for(int i=1;i<h-1;i++)check(bool(f>>rows[i]));
        ++checked;
        init(); D=det[h]; setPs(); createMasks();
        if(!valid)continue;
        pairs.clear();edges=0;minq=0;
        threshold=table?0:2;
        rec(0,0,0,0);
        if(table)check(972*((pairs.size()+63)/64)<(size_t(1)<<31));
        max_trits=max(max_trits,pairs.size());
        ll nstrong=0;
        for(auto a:pairs)if(a.r>2*D){
            int mask=L-1-a.x-a.y;
            if(mask&valid)nstrong+=1LL<<__builtin_popcount(mask);
        }
        // At most four initial options at either vertex.
        check(16*nstrong<(1LL<<31));
        max_strong=max(max_strong,nstrong);
    }
    check(checked==expected);
    cout<<name<<" "<<checked<<" max_"<<(table?"all":"strong")<<"_trits="<<max_trits
        <<" max_strong_pairs="<<max_strong<<endl;
}
int main(){
    measure("large/mid3.txt",19,2861,true);
    measure("closeinner/S18_6.txt",19,3,false);
    measure("closeinner/S18_2.txt",19,3837,false);
    measure("sixsearch/S19.txt",20,3000,false);
    return 0;
}
