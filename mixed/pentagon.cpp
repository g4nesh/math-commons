// Finite domains and integer sum propagation for a fixed induced cycle.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using vec=vector<int>;
using Doms=vector<vec>;
using tuple11=array<int,11>;
struct Row{int m,k,w[5],l[5];};
map<pair<int,int>,vector<tuple11>> choices;
vector<Row> rows;
int d;
int neg(Row r){return r.m&3;}
int pos(Row r){return (r.m>>2)-1;}
bool contact(Row r,int z){int t=pos(r);return (t>=0 && t<5 && (z==t || (z+1)%5==t)) || t==5+z;}
int q,p,H[5],B[5],I[11],P[11][11],R[11][5];
Row T[11];
vector<const vector<tuple11>*> patterns;
map<string,int64_t> stat;
#define PAIRS(i,j) for(int i=0;i<11;++i)for(int j=0;j<i;++j)
#define CYCLE(z) for(int z=0;z<5;++z)
#define ROW(i) for(int i=0;i<11;++i)

struct Term{int id;vec val;};
struct Bound{int lo,hi;vector<Term> terms;};
vector<Bound> eq;
int variable(Doms &D,int n){
    assert(n>0);
    int x=D.size();
    D.emplace_back(n);
    iota(D.back().begin(),D.back().end(),0);
    return x;
}
void add(int a,int b,vector<Term> terms){eq.push_back({a,b,move(terms)});}
void exact(int v,vector<Term> terms){add(v,v,move(terms));}
template<class F> Term fn(int e,F f){
    Term t{e,{}};
    for(auto &o:*patterns[e])t.val.push_back(f(o));
    return t;
}
bool propagate(Doms &D){
    bool changed;
    do{
        changed=false;
        for(auto &b:eq){
            int L=0,U=0,l[200],h[200],j=0;
            assert(b.terms.size()<=200);
            for(auto &t:b.terms){
                int a=999,c=-999;
                for(int i:D[t.id]){a=min(a,t.val[i]);c=max(c,t.val[i]);}
                l[j]=a;h[j++]=c;L+=a;U+=c;
            }
            if(L>b.hi || U<b.lo)return false;
            if(L>=b.lo && U<=b.hi)continue;
            j=0;
            for(auto &t:b.terms){
                int a=b.lo-U+h[j],c=b.hi-L+l[j];
                if(a>l[j] || c<h[j]){
                    auto &v=D[t.id];
                    int k=0;
                    for(int i:v)if(a<=t.val[i] && t.val[i]<=c)v[k++]=i;
                    if(!k)return false;
                    if(k<int(v.size())){changed=true;v.resize(k);}
                }
                ++j;
            }
        }
    }while(changed);
    return true;
}
Term tag(int x){return {x,{1,0,0,1}};}
Term charge(int x){return {x,{-1,0,1,2}};}
bool marked(int z){return H[z]==3 || H[z]==6;}
bool setup(Doms &D){
    eq.clear();patterns.clear();
    vector<Term> fees,weights;
    int available=65;
    PAIRS(i,j){
        auto &O=choices.at(minmax(I[i],I[j]));
        int e=P[i][j]=P[j][i]=variable(D,O.size());
        patterns.push_back(&O);
        weights.push_back(fn(e,[](auto &o){return o[10];}));
        if(q && d>=0 && (!neg(T[i]) || !neg(T[j])) && !(pos(T[i])==d && pos(T[j])==d))
            fees.push_back(fn(e,[](auto &o){
                return int(o[10]==1 && *max_element(o.begin(),o.begin()+5)>=2);
            }));
    }
    ROW(i){
        Row r=T[i];available+=4*r.k;
        CYCLE(z){
            available-=r.w[z];
            int x=R[i][z]=variable(D,4);
            if(!r.w[z]){
                if(z<neg(r))D[x]={2,3};
                else D[x]=contact(r,z)?vec{3}:vec{1};
            }else if(r.w[z]==1 && contact(r,z) && z>=neg(r))D[x]={2,3};
            fees.push_back(tag(x));
            vector<Term> a,b;
            ROW(j)if(i!=j){
                int e=P[i][j];
                a.push_back(fn(e,[z](auto &o){return o[z];}));
                b.push_back(fn(e,[z](auto &o){return o[z+5];}));
            }
            exact(2*r.l[z],move(b));
            a.push_back({x,{1,0,-1,-2}});
            exact(4*r.w[z]-r.l[z]-r.l[(z+1)%5],move(a));
            if(neg(r)==2 && !r.w[z] && ((z==0 && r.l[0]) || (z==1 && r.l[2])))D[x]={3};
        }
        auto sees=[r](int z){return z<neg(r) || contact(r,z) || r.w[z];};
        CYCLE(z)if(sees((z+4)%5)&&sees((z+1)%5)&&!sees((z+3)%5)&&!sees((z+2)%5)){
            int n=marked(z)+marked((z+1)%5)+(z<q && !neg(r));
            if(q && d>=0 && (d==z || (z+1)%5==d) && pos(r)!=d && (z<q)==bool(neg(r)))++n;
            if(n)add(n,2,{tag(R[i][(z+4)%5]),tag(R[i][(z+1)%5])});
        }
    }
    CYCLE(z){
        vector<Term> a;
        ROW(i)a.push_back(charge(R[i][z]));
        exact(B[z],move(a));
    }
    add(0,p,move(fees));
    add(0,available,move(weights));
    return propagate(D);
}

bool faces(Doms &D){
    ROW(i)CYCLE(z)if(d>=0 && z>=neg(T[i]) && !contact(T[i],z) && T[i].w[z]==1)
        ROW(j)if(i!=j)add(-1,0,{fn(P[i][j],[z](auto &o){return int(o[z]>=2);}),{R[i][z],{0,0,0,-1}}});
    if(!propagate(D))return false;
    ++stat["unit"];
    CYCLE(z){
        vector<Term> pairFaces[55],incident[11],all;
        bool live[55]{};
        auto delta=[z](int i,int j){return int(q==1 && z==0 && neg(T[i]) && neg(T[j]));};
        auto value=[z](auto &o){return 2*o[z]-o[5+z]-o[5+(z+1)%5];};
        PAIRS(i,j){
            int e=P[i][j];
            for(int a:D[e])if(value((*patterns[e])[a])+delta(i,j)>0)live[e]=true;
        }
        PAIRS(i,j)for(int k=0;k<j;++k)if(live[P[i][j]]&&live[P[i][k]]&&live[P[j][k]]){
            if(q==1 && z==0 && neg(T[i]) && neg(T[j]) && neg(T[k]))continue;
            int x=variable(D,d<0?3:2);
            for(int e:{P[i][j],P[i][k],P[j][k]})pairFaces[e].push_back({x,{0,1,2}});
            for(int v:{i,j,k})incident[v].push_back({x,{0,1,2}});
            all.push_back({x,{0,1,2}});
        }
        exact(B[z]+int(q==1 && z==0),move(all));
        PAIRS(i,j){
            int e=P[i][j];
            pairFaces[e].push_back(fn(e,[&](auto &o){return -value(o);}));
            exact(delta(i,j),move(pairFaces[e]));
        }
        ROW(i){
            incident[i].push_back({R[i][z],{1,0,-1,-2}});
            int base=4*T[i].w[z]-2*T[i].l[z]-2*T[i].l[(z+1)%5];
            exact(base+int(q==1 && z==0 && neg(T[i])),move(incident[i]));
        }
    }
    return propagate(D);
}
bool branch(Doms &D,int depth){
    ++stat["nodes"];
    int e=-1,t=-1,score=9999;
    for(int j=5;j<10;++j){
        int n=0,x=-1;
        for(int i=0;i<55;++i){
            int f=(*patterns[i])[D[i][0]][j];
            for(int a:D[i])if((*patterns[i])[a][j]!=f){x=i;++n;break;}
        }
        if(n && n<score){e=x;t=j;score=n;}
    }
    if(e<0 || depth==0)return true;
    for(int f:{0,1}){
        Doms copy=D;
        copy[e].clear();
        for(int a:D[e])if((*patterns[e])[a][t]==f)copy[e].push_back(a);
        assert(!copy[e].empty());
        if(propagate(copy)&&branch(copy,depth-1))return true;
    }
    return false;
}
using Pair = pair<int,int>;
map<Pair,pair<tuple11,tuple11>> bounds;
void prepare(Pair e){
    tuple11 l,h;l.fill(999);h.fill(-999);
    for(auto &o:choices.at(e))for(int t=0;t<10;++t){
        l[t]=min(l[t],o[t]);h[t]=max(h[t],o[t]);
    }
    bounds[e]={l,h};
}
bool pretest(){
    tuple11 lo[11]{},hi[11]{};
    ROW(i){
        for(int j=i+1;j<11;++j){
            auto &[l,h]=bounds.at(minmax(I[i],I[j]));
            for(int t=0;t<10;++t){
                lo[i][t]+=l[t];hi[i][t]+=h[t];
                lo[j][t]+=l[t];hi[j][t]+=h[t];
            }
        }
        CYCLE(t){
            int need=2*T[i].l[t];
            if(need<lo[i][5+t] || need>hi[i][5+t])return false;
            int base=4*T[i].w[t]-T[i].l[t]-T[i].l[(t+1)%5];
            int a=-p,b=1+p;
            if(!T[i].w[t]){
                a=contact(T[i],t)?2:int(t<neg(T[i]));
                b=a?2:0;
            }
            if(base+b<lo[i][t] || base+a>hi[i][t])return false;
        }
    }
    return true;
}
void run(){
    Doms D;
    ++stat["read"];
    if(!pretest())return;
    ++stat["early"];
    if(!setup(D))return;
    ++stat["sums"];
    if(!faces(D))return;
    ++stat["faces"];
    if(!branch(D,55))return;
    ++stat["left"];
    cout<<"open "<<q<<" "<<p<<" ";
    for(int x:H)cout<<x;
    for(int x:I)cout<<" "<<x;
    cout<<endl;
}
int main(int argc,char **argv){
    assert(argc==2);d=stoi(argv[1]);
    ios_base::sync_with_stdio(false);cin.tie(nullptr);
    char c;
    while(cin>>c){
        if(c=='R'){
            Row x;cin>>x.m>>x.k;
            for(int &v:x.w)cin>>v;
            for(int &v:x.l)cin>>v;
            rows.push_back(x);
        }else if(c=='P'){
            int i,j,n;cin>>i>>j>>n;
            auto &a=choices[{i,j}];a.resize(n);
            for(auto &o:a)for(int &x:o)cin>>x;
            prepare({i,j});
        }else if(c=='T'){
            cin>>q>>p;
            for(int &x:H)cin>>x;
            for(int &x:B)cin>>x;
            ROW(i){cin>>I[i];T[i]=rows.at(I[i]);}
            assert(q>=0);
            run();
        }else{
            assert(c=='Z');
            int a,b,m,r;cin>>a>>m>>b>>r;
            assert(cin && stat["read"]==r && m==d && !stat.count("left"));
            cout<<"q="<<a<<" edge="<<m<<" profiles="<<b;
            for(auto &[x,n]:stat)cout<<" "<<x<<"="<<n;
            cout<<endl;
            return 0;
        }
        assert(cin);
    }
    return 1;
}
