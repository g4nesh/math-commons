// Independent brute force on five labels, including infeasible signatures.
#define main graph_main
#include "bipartite.cpp"
#undef main

int main(){
    // Two edge-disjoint 7-cycles with common vertex 0. The cache
    // must not silently cut off a 14-edge even selection.
    Link L{};
    for(int a:{1,7}){
        int prev=0;
        for(int i=a;i<a+6;i++){L.free.push_back(bit(prev)|bit(i));prev=i;}
        L.free.push_back(bit(prev)|1);
    }
    L.possible.assign(15,0);
    for(int i=13;i>=0;--i)L.possible[i]=L.possible[i+1]|L.free[i];
    vector<Pattern> found;
    makeList(L,found,0,0,0,0);
    assert(found.size()==4 && found.back().n==14);
    cout<<"Even cache retains 14 edges"<<endl;
    vector<vec> triangles;
    for(int x=0;x<32;++x)if(pc(x)==3){
        vec t;EACH(v,x)t.push_back(v);
        triangles.push_back(t);
    }
    set<pair<vec,Mask>> good;
    for(int mask=0;mask<1024;++mask){
        vec d(5);Mask p=0;
        EACH(t,mask){
            auto v=triangles[t];
            for(int i:v)++d[i];
            for(int i:v)for(int j:v)if(i<j)p^=edge(i,j);
        }
        good.insert({d,p});
    }
    for(auto &key:good)assert(feasible(key.first,key.second));
    int checks=0;
    for(int code=0;code<1024;++code){
        vec d(5);
        int sum=0;
        for(int i=0;i<5;++i)sum+=d[i]=(code>>(2*i))&3;
        if(sum%3)continue;
        for(Mask p=0;p<1024;++p){
            assert(feasible(d,p)==bool(good.count({d,p})));
            ++checks;
        }
    }
    cout<<"Triangle signatures "<<good.size()<<", comparisons "<<checks<<endl;
    // Directly enumerate all simple even graphs on four labels and both
    // exceptional coefficient signs, including each negative edge in turn.
    int tri=0,square=0;
    for(int mask=1;mask<64;++mask){
        int p=0;
        for(int i=0;i<4;++i)for(int j=0;j<i;++j)
            if(mask&edge(i,j))p^=bit(i)|bit(j);
        if(p)continue;
        int n=pc(mask);
        assert(n==3 || n==4);
        for(int i=0;i<6;++i)if(mask&bit(i)){
            int w=(n-2+1)/4,coef=4*w-(n-2);
            assert(w==0 && ((n==3 && coef==-1)||(n==4 && coef==-2)));
            if(n==3)++tri;else ++square;
        }
    }
    assert(tri==12 && square==12);
    cout<<"Signed missing triangles "<<tri<<", squares "<<square<<endl;
}
