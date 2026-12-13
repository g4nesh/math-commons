#include <bits/stdc++.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using vec=vector<int>;
using tuple11=array<int,11>;
struct Row{int m,k,w[5],l[5];int c,t;};
vector<Row> rows;
int id,G[5],p,H[5],B[5],I[11];
int unk,overlap;
Row T[11];
int pc(int x){return __builtin_popcount(unsigned(x));}
using pat=vector<tuple11>;
struct Pair{vec fees,jump;pat a;tuple11 low,high;};
map<pair<int,int>,Pair> cachepair;
map<string,long long> stat;
#define PAIRS(i,j) for(int i=0;i<11;++i)for(int j=0;j<i;++j)
#define CYCLE(z) for(int z=0;z<5;++z)
#define ROW(i) for(int i=0;i<11;++i)
int prev5(int i){return (i+4)%5;}
int next5(int i){return (i+1)%5;}
int e(int i){return G[i]&G[prev5(i)];}
int nrow(int i,int z){return pc(T[i].m&e(z));}

struct Box{
    int low[6],high[6];bool ok;
    void reset(){fill(low,low+6,99);fill(high,high+6,-99);ok=false;}
    void add(const int *fee){
        ok=true;
        CYCLE(z){low[z]=min(low[z],fee[z]);high[z]=max(high[z],fee[z]);}
        int s=accumulate(fee,fee+5,0);
        low[5]=min(low[5],s);high[5]=max(high[5],s);
    }
};
struct Rate {Box plain,paid; int jump;};
vector<Rate> rate;
int whoPays,strict;
bool tagC(int c){return c==-1 || c==2;}
bool prepare(int ix){
    Row&r=rows[ix];
    auto&d=rate[ix]; d.plain.reset(); d.paid.reset(); d.jump=0;
    static int c[5];
    int ge[5],low[5],high[5],active[5];
    CYCLE(z)active[z]=r.w[z] || (r.m&G[z]);
    CYCLE(z){
        int u=prev5(z),v=next5(z);
        ge[z]=-10;
        if(active[u]&&active[v]&&!active[prev5(u)]&&!active[next5(v)]){
            if(r.w[u]!=1 || r.w[v]!=1)return false;
            if(!(r.m&(G[u]|G[v])) && pc(r.m)==pc(G[z]))ge[z]=H[z]+H[v]-8;
        }
        int q=pc(r.m&G[z]);
        low[z]=-1;high[z]=2;
        if(!r.w[z]){
            if(q==0)low[z]=high[z]=0;
            if(q==1)low[z]=1;
        }
        low[z]=max(low[z],3*max(r.l[z],r.l[v])-4*r.w[z]-2*q);
        int a=1-r.l[z],b=1-r.l[v];
        if(r.w[z]-1+min(0,a)+min(0,b)<-1 || r.w[z]-1+max(0,a)+max(0,b)>1)d.jump|=1<<z;
    }
    auto go=[&](auto&&self,int i,int n)->void{
        if(i==5){
            if(n<r.t)return;
            CYCLE(z)if(ge[z]>-10){
                int u=prev5(z),v=next5(z);
                int tags=tagC(c[u])+tagC(c[v]);
                int prior=tagC(H[z]-4)+tagC(H[v]-4);
                if(tags<prior || (tags==prior && c[u]+c[v]<ge[z]))return;
            }
            (n?d.paid:d.plain).add(c);
            return;
        }
        for(c[i]=max(low[i],-int(p>n));c[i]<=min(high[i],1+int(p>n));++c[i])
            self(self,i+1,n+tagC(c[i]));
    };
    go(go,0,0);
    if(!d.plain.ok)r.t=1;
    return d.plain.ok || d.paid.ok;
}
bool budget(){
    int need[6],lo[6]={},hi[6]={};
    int fixed=-1;
    copy(B,B+5,need);need[5]=accumulate(B,B+5,0);
    ROW(i){
        Box &b=rate[I[i]].plain;
        if(!b.ok){if(fixed!=-1)return false;fixed=i;continue;}
        for(int z=0;z<=5;z++){lo[z]+=b.low[z];hi[z]+=b.high[z];}
    }
    whoPays=0;
    for(int i=-1;i<(p?11:0);++i){
        if(fixed!=-1 && i!=fixed)continue;
        if(i>=0&&!rate[I[i]].paid.ok)continue;
        bool good=true;
        for(int z=0;z<=5;z++){
            int a=lo[z],b=hi[z];
            if(i>=0){
                Rate&r=rate[I[i]];
                a+=r.paid.low[z];b+=r.paid.high[z];
                if(r.plain.ok){a-=r.plain.low[z];b-=r.plain.high[z];}
            }
            if(a>need[z] || b<need[z]){good=false;break;}
        }
        if(good)whoPays|=1<<(i+1);
    }
    return whoPays!=0;
}

void make(int i,int j,Pair& L){
    Row &x=rows[i],&y=rows[j];
    if(x.k+y.k>1)return;
    int m=x.m&y.m;
    for(int w=x.k+y.k;w<=2+x.k+y.k;w++){
        if(!w){bool skip=false; CYCLE(z)skip|=(!x.w[z]&&!y.w[z]); if(skip)continue;}
        tuple11 v{};
        v[10]=w;
        int lo[5],hi[5],ff[5],cap[5];
        bool ok=true;
        CYCLE(z){
            int n=pc(G[z]&m);
            int nn=pc(e(z)&m);
            assert(nn<2);
            int base=w-2-x.k-y.k+x.w[z]+y.w[z];
            lo[z]=max(-int(n==2),base-1);
            hi[z]=min(4-n,base+1);
            for(auto [wt,g]:{pair{x.w[z],pc(x.m&G[z])},pair{y.w[z],pc(y.m&G[z])},pair{w,pc(m)+unk}}){
                if(!wt&&!g)hi[z]=min(0,hi[z]);
                else hi[z]=min(hi[z],(4*wt+2+2*g)/3-n);
            }
            if(lo[z]>hi[z])ok=false;
            ff[z]=-nn;
            cap[z]=nn?-1:int((w||m||unk)&&(x.l[z]+pc(x.m&e(z))>0)&&(y.l[z]+pc(y.m&e(z))>0));
        }
        if(!ok)continue;
        int h[5],b[5],base=w-1-x.k-y.k;
        auto fill=[&](auto&&self,int a)->void{
            if(a<5){
                for(int s=lo[a];s<=hi[a];s++){
                    v[a]=s;h[a]=x.w[a]+y.w[a]-1-s;
                    if(a>=2&&abs(base+h[a]+h[a-2])>1)continue;
                    if(a>=3&&abs(base+h[a]+h[a-3])>1)continue;
                    self(self,a+1);
                }
            }else if(a<10){
                int z=a-5;
                for(int d=ff[z];d<=cap[z];d++){
                    v[a]=d;b[z]=1-x.l[z]-y.l[z]+d;
                    if(abs(base+h[z]+h[prev5(z)]+b[z])>1)continue;
                    self(self,a+1);
                }
            }else{
                CYCLE(z){
                    int n=pc(G[z]&m);
                    int fixed=0;
                    for(int a:{1,2})if((G[z]&a)&&(m&a)){
                        bool singleton=!(e(z)&a)&&!(e(next5(z))&a);
                        fixed+=singleton;
                    }
                    int npos=2*v[z]-v[z+5]-v[next5(z)+5]+fixed;
                    if(npos<0)return;
                    if((!w&&!(m||unk))||(!x.w[z]&&!(G[z]&x.m))||(!y.w[z]&&!(G[z]&y.m))){
                        if(npos)return;
                    }
                    (void)n;
                }
                for(int mask=0;mask<32;mask++)if(pc(mask)>=3){
                    int d=base;
                    CYCLE(z)if(mask>>z&1){d+=h[z];if(mask>>prev5(z)&1)d+=b[z];}
                    if(abs(d)>1)return;
                }
                // Necessary exceptions comparing ordinary missing-contact triangles.
                int cost=0;
                CYCLE(z){
                    int d=pc(G[z]&m);
                    int positive=v[z]+d;
                    if(3*positive>4*w+2*(pc(m)+unk)+1)cost|=1024;
                    for(int s:{0,1}){
                        Row&r=s?y:x;
                        Row&o=s?x:y;
                        int N=G[z]&r.m;
                        int mark=1<<(s*5+z);
                        if(3*positive>4*r.w[z]+2*pc(N)+1)cost|=mark;
                        if(r.w[z]||pc(N)!=1)continue;
                        for(int t:{z,next5(z)})if(r.l[t]>0){
                            if(v[t+5]!=int(bool(o.m&N)))cost|=mark;
                            if(v[z]!=0)cost|=mark;
                        }
                        if(w==0&&positive>0&&!(o.m&N)&&!unk&&!(r.m&o.m))return;
                    }
                }
                if(pc(cost)>1)return;
                int jump=0;
                CYCLE(z){
                    int a=h[z],u=b[z],t=b[next5(z)];
                    if(a+min(0,u)+min(0,t)<-1 || a+max(0,u)+max(0,t)>1)jump|=1<<z;
                }
                L.jump.push_back(jump);
                L.fees.push_back(cost);
                if(L.a.empty())L.low=L.high=v;
                else for(int i=0;i<11;i++){L.low[i]=min(L.low[i],v[i]);L.high[i]=max(L.high[i],v[i]);}
                L.a.push_back(v);
            }
        };
        fill(fill,0);
    }
}
Pair& opt(int i,int j){
    auto [it,newpair]=cachepair.try_emplace(minmax(i,j));
    if(newpair)make(min(i,j),max(i,j),it->second);
    return it->second;
}
vector<vec> classes;
vec lists[4];
int rem[5],Y[12][5],W[12][5];
void run();
bool check(){
    int price=0;strict=0;
    CYCLE(z){
        int n=0,miss=0,degree=0;
        int u=0;
        ROW(i)u+=T[i].l[z]+nrow(i,z)>0;
        if((u-1)/2*u<H[z]+2*pc(e(z)))return false;
        B[z]=-H[z]-H[next5(z)];
        ROW(i){
            Row r=T[i];
            B[z]+=2*r.w[z];
            n+=r.w[z]>0;
            miss+=!r.w[z]&&pc(G[z]&r.m)==1;
            degree+=r.w[z]||bool(G[z]&r.m);
        }
        if(degree<5)return false;
        int bad=0;
        ROW(i)if(!T[i].w[z] && !(T[i].m&G[z])){
            bad+=T[i].w[prev5(prev5(z))]!=1;
            bad+=T[i].w[next5(next5(z))]!=1;
        }
        if(degree<=6 || (degree==7 && bad) || (degree==8 && bad>2))strict|=1<<z;
        price+=max({0,miss-B[z],B[z]-degree});
    }
    if(price>p||!budget())return false;
    ROW(i)if(rate[I[i]].jump&strict)return false;
    ++stat["charged"];
    ROW(i){
        int lo[10]{},hi[10]{};
        ROW(j)if(i!=j){
            Pair&v=opt(I[i],I[j]);
            assert(!v.a.empty());
            for(int z=0;z<10;z++){lo[z]+=v.low[z];hi[z]+=v.high[z];}
        }
        CYCLE(z){
            const Row&r=T[i];
            if(lo[z+5]>2*r.l[z]||hi[z+5]<2*r.l[z])return false;
            int v=4*r.w[z]-r.l[z]-r.l[next5(z)];
            int a=-1,b=2;
            if(!r.w[z]){
                int d=pc(r.m&G[z]);
                if(!d)a=b=0;
                else if(d==1)a=1;
            }
            if(lo[z]>v+b||hi[z]<v+a)return false;
        }
    }
    int mark=0;
    PAIRS(i,j){
        Pair&v=opt(I[i],I[j]);
        if(find(v.fees.begin(),v.fees.end(),0)!=v.fees.end())continue;
        for(int h:v.fees)if(h==1024){goto nextpair;}
        {int x=I[i]<=I[j]?i:j,y=i+j-x;
        int h=v.fees.front();
        if(any_of(v.fees.begin(),v.fees.end(),[h](int a){return h!=a;}))continue;
        int z=__builtin_ctz(h);
        int slot=1+5*(z<5?x:y)+z%5;
        if(mark&&mark!=slot)return false;
        mark=slot;}
        nextpair:;
    }
    ++stat["passed"];
    return true;
}
using Col=array<short,5>;
struct Group {Col l;vec r;int cost;};
vector<Group> group;
bool ready[11];
int slots[11],mleft[4],taken[11][5];
int totalfee[11];
void assignrow(int i,int remain,int flags){
    if(i==11){++stat["tables"];if(check())run();return;}
    auto&gr=group[slots[i]];
    for(int ix:gr.r){
        Row&r=rows[ix];
        
        if(!mleft[r.m]||r.k>flags||r.t>remain)continue;
        if(i&&slots[i]==slots[i-1]&&ix<I[i-1])continue;
        bool ok=true;
        int ff[5]{},contrib[11][5]{};
        for(int j=0;j<i&&ok;j++){
            auto&v=opt(ix,I[j]);
            if(v.a.empty()||(!p&&find(v.fees.begin(),v.fees.end(),0)==v.fees.end())){ok=false;break;}
            CYCLE(z){
                ff[z]+=(contrib[j][z]=v.low[5+z]+int((T[j].m&r.m&e(z))!=0));
                if(taken[j][z]+contrib[j][z]>2*T[j].l[z]+pc(T[j].m&e(z))){ok=false;break;}
                if(ff[z]>2*r.l[z]+pc(r.m&e(z))){ok=false;break;}
            }
        }
        if(!ok)continue;
        I[i]=ix;T[i]=r;
        for(int j=0;j<i;j++)CYCLE(z)taken[j][z]+=contrib[j][z];
        CYCLE(z)taken[i][z]=ff[z];
        --mleft[r.m];assignrow(i+1,remain-r.t,flags-r.k);++mleft[r.m];
        for(int j=0;j<i;j++)CYCLE(z)taken[j][z]-=contrib[j][z];
    }
}
void finishprofile(vec L){
    CYCLE(z){
        int n=0;for(int j:L)n+=group[j].l[z]>0;
        if(!e(z)&&((n-1)/2*n<H[z]))return;
    }

    ++stat["shapes"];
    sort(L.begin(),L.end(),[](int x,int y){return pair{group[x].r.size(),x}<pair{group[y].r.size(),y};});
    copy(L.begin(),L.end(),slots);
    for(auto &M:classes){
        if(count(M.begin(),M.end(),3)+count(G,G+5,3)!=overlap)continue;
        fill(mleft,mleft+4,0);mleft[0]=11-M.size();
        for(int a:M)mleft[a]++;
        assignrow(0,p,1);
    }
}
void beginH(){
    map<Col,int> idx;group.clear();
    for(auto&l:lists)for(int i:l){
        Col c;CYCLE(z)c[z]=rows[i].l[z];
        auto [it,n]=idx.emplace(c,group.size());
        if(n)group.push_back({c,{},rows[i].c});
        group[it->second].r.push_back(i);
    }
    for(auto&g:group)sort(g.r.begin(),g.r.end());
    sort(group.begin(),group.end(),[](auto&x,auto&y){return x.cost<y.cost;});
    int surplus=-22,count=0; CYCLE(z)surplus+=H[z];
    while(count<int(group.size())&&!group[count].cost)count++;
    vec L;
    for(int sz=0;sz<=surplus;sz++){
        map<Col,vector<vec>> tails;
        auto high=[&](auto&& self,int start,int n,int s,Col t)->void{
            if(!n){if(!s)tails[t].push_back(L);return;}
            for(int j=start;j<int(group.size());++j){
                auto&g=group[j];if(g.cost*n>s)break;
                Col u;CYCLE(z)u[z]=t[z]+g.l[z];
                L.push_back(j);self(self,j,n-1,s-g.cost,u);L.pop_back();
            }
        };
        high(high,count,sz,surplus,Col{});
        if(tails.empty())continue;
        Col target;CYCLE(z)target[z]=H[z];
        auto low=[&](auto&& self,int start,int n,Col t)->void{
            if(!n){
                auto it=tails.find(t);if(it==tails.end())return;
                for(auto&M:it->second){
                    vec U=L;U.insert(U.end(),M.begin(),M.end());
                    finishprofile(U);
                }return;
            }
            for(int j=start;j<count;++j){
                auto&g=group[j];Col u;bool ok=true;
                CYCLE(z){u[z]=t[z]-g.l[z];if(u[z]<-1)ok=false;}
                if(!ok)continue;
                L.push_back(j);self(self,j,n-1,u);L.pop_back();
            }
        };
        low(low,0,11-sz,target);
    }
}
int main(int argc,char**argv){
    overlap=argc>1?stoi(argv[1]):0;
    char c;
    ios_base::sync_with_stdio(false);cin.tie(nullptr);
    while(cin>>c){
        if(c=='G'){
            cin>>id;int mask=0;CYCLE(z){cin>>G[z];mask|=G[z];}unk=2-pc(mask);
            stat.clear();rows.clear();cachepair.clear();classes.clear();
        }else if(c=='M'){
            int n;cin>>n;while(n--){int m;cin>>m;vec s(m);for(int&i:s)cin>>i;classes.push_back(s);}
        }else if(c=='R'){
            Row r{};cin>>r.m>>r.k;r.c=-2;
            CYCLE(z)cin>>r.w[z];CYCLE(z){cin>>r.l[z];r.c+=r.l[z];}
            assert(r.c>=0);rows.push_back(r);
        }else if(c=='H'){
            for(auto&l:lists)l.clear();
            cin>>p;CYCLE(z)cin>>H[z];int n;cin>>n;
            rate.resize(rows.size());while(n--){int i,t;cin>>i>>t;rows[i].t=t;if(prepare(i))lists[rows[i].m].push_back(i);}
            beginH(); if(getenv("STATS")){CYCLE(z)cerr<<H[z];for(auto &v:stat)cerr<<" "<<v.first<<"="<<v.second;cerr<<endl;}
        }else if(c=='Z'){
            if(id==3)assert(1<=overlap && overlap<=3);
            if(id==4 || id==6)assert(overlap==0 || overlap==1);
            assert(!stat.count("left"));
            cout<<id<<" rows "<<rows.size()<<" pairs "<<cachepair.size();for(auto &[a,b]:stat)cout<<" "<<a<<"="<<b;cout<<endl;
        }else assert(false);
    }
}


using Doms=vector<vec>;
int P[11][11],R[11][5];
vector<const pat*> patterns;
bool single(int z,int a){
    return G[z]&a && !(e(z)&a) && !(e(next5(z))&a);
}
int negcount(int z,int m){return int((m&1)&&single(z,1))+int((m&2)&&single(z,2));}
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
        auto &O=opt(I[i],I[j]).a;
        int e=P[i][j]=P[j][i]=variable(D,O.size());
        patterns.push_back(&O);
        auto &v=opt(I[i],I[j]);
        D[e].clear();for(int f=0;f<int(O.size());f++)if((!v.fees[f]||p) && !(v.jump[f]&strict))D[e].push_back(f);
        if(D[e].empty())return false;

        weights.push_back(fn(e,[](auto &o){return o[10];}));
        if(!unk && !(T[i].m & T[j].m))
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

                int d=pc(r.m&G[z]);
                if(!d)D[x]={1};
                else if(d==1)D[x]={2,3};
            }
            auto&r0=rate[I[i]];
            int lo=10,hi=-10;
            if((whoPays>>(i+1))&1){lo=r0.paid.low[z];hi=r0.paid.high[z];}
            if(whoPays&~(1<<(i+1))){lo=min(lo,r0.plain.low[z]);hi=max(hi,r0.plain.high[z]);}
            auto&vals=D[x];
            vals.erase(remove_if(vals.begin(),vals.end(),[&](int y){return y-1<lo || y-1>hi;}),vals.end());
            if(vals.empty())return false;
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

            if(r.w[z]==1 && !(r.m&G[z]) && max(r.l[z],r.l[next5(z)])>=2)D[x]={3};
        }
        auto sees=[&](int z){return (G[z]&r.m) || r.w[z];};
        CYCLE(z)if(sees(prev5(z))&&sees(next5(z))&&!sees((z+3)%5)&&!sees((z+2)%5)){
            int d=pc(e(z))+pc(e(next5(z)))-pc(r.m&G[prev5(z)])-pc(r.m&G[next5(z)]);
            int n=marked(z)+marked(next5(z))+int(d>0||(d==0&&!unk&&pc(r.m)<pc(G[z])));
            if(n)add(n,2,{tag(R[i][prev5(z)]),tag(R[i][next5(z)])});
        }
    }
    CYCLE(z){
        vector<Term> a;
        ROW(i)a.push_back(charge(R[i][z]));
        exact(B[z],move(a));
    }
    if(p)PAIRS(i,j){
        auto &v=opt(I[i],I[j]);int f=P[i][j];
        int x=I[i]<=I[j]?i:j,y=i+j-x;
        for(int s:{0,1})CYCLE(z){
            vec F;
            for(int h:v.fees)F.push_back((h>>(5*s+z))&1);
            if(count(F.begin(),F.end(),1))add(-1,0,{{f,move(F)},{R[s?y:x][z],{0,0,0,-1}}});
        }
    }
    add(0,p,move(fees));
    add(0,available,move(weights));
    return propagate(D);
}

bool faces(Doms &D){
    ROW(i)CYCLE(z)if(!(G[z]&T[i].m) && T[i].w[z]==1)
        ROW(j)if(i!=j)add(-1,0,{fn(P[i][j],[z](auto &o){return int(o[z]>=2);}),{R[i][z],{0,0,0,-1}}});
    if(!propagate(D))return false;
    ++stat["unit"];
    CYCLE(z){
        vector<Term> pairFaces[55],incident[11],all;
        bool live[55]{};
        auto neg=[z](int i,int j){return negcount(z,T[i].m&T[j].m);};
        auto value=[z](auto &o){return 2*o[z]-o[5+z]-o[5+(z+1)%5];};
        PAIRS(i,j){
            int e=P[i][j];
            for(int a:D[e])if(value((*patterns[e])[a])+neg(i,j)>0)live[e]=true;
        }
        PAIRS(i,j)for(int k=0;k<j;++k)if(live[P[i][j]]&&live[P[i][k]]&&live[P[j][k]]){
            if(negcount(z,T[i].m&T[j].m&T[k].m))continue;
            int x=variable(D,2);
            for(int e:{P[i][j],P[i][k],P[j][k]})pairFaces[e].push_back({x,{0,1,2}});
            for(int v:{i,j,k})incident[v].push_back({x,{0,1,2}});
            all.push_back({x,{0,1,2}});
        }
        exact(B[z]+negcount(z,3),move(all));
        PAIRS(i,j){
            int e=P[i][j];
            pairFaces[e].push_back(fn(e,[&](auto &o){return -value(o);}));
            exact(neg(i,j),move(pairFaces[e]));
        }
        ROW(i){
            incident[i].push_back({R[i][z],{1,0,-1,-2}});
            int base=4*T[i].w[z]-2*T[i].l[z]-2*T[i].l[(z+1)%5];
            exact(base+negcount(z,T[i].m),move(incident[i]));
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

bool early(){
    int tags=0;ROW(i)tags+=T[i].t;
    static vector<int> vals[55];
    static const pat* L[55];
    static int who[11][11];
    int k=0,ord[11];
    iota(ord,ord+11,0);
    PAIRS(i,j){
        int x=I[i]<=I[j]?i:j, y=i+j-x;
        Pair &v=opt(I[i],I[j]);
        L[k]=&v.a;
        who[i][j]=who[j][i]=k;
        vals[k].clear();
        int allow=((p && (whoPays&1))?1024:0)|((whoPays>>(1+x)&1)?31:0)|((whoPays>>(1+y)&1)?992:0);
        for(int a=0;a<int(v.a.size());a++)if(!(v.fees[a]&~allow) && !(v.jump[a]&strict)){
            auto&o=v.a[a];
            if(!(allow&1024)&&!unk&&!(T[i].m&T[j].m)&&o[10]==1&&*max_element(o.begin(),o.begin()+5)>=2)continue;
            vals[k].push_back(a);
        }
        if(vals[k].empty())return false;
        ++k;
    }
    bool changed;
    do{
        changed=false;
        ROW(i)for(int c=9;c>=0;c--){
            int z=c%5;
            auto&r=T[i];
            int y=4*r.w[z]-r.l[z]-r.l[next5(z)];
            int p0=y,q0=y;
            bool exc=T[i].t||tags<p;
            if(c>=5)p0=q0=2*r.l[z];
            else if(r.w[z]||(G[z]&r.m)){
                p0+=(!r.w[z]&&pc(G[z]&r.m)==1)?1:-int(exc);
                q0+=1+int(exc);
            }
            int lo[11],hi[11],a=0,b=0;
            ROW(j)if(i!=j){
                int r=who[i][j];
                auto&v=*L[r];
                int x=9,y=-9;
                for(int o:vals[r]){int f=v[o][c];x=min(x,f);y=max(y,f);}
                a+=(lo[j]=x);b+=(hi[j]=y);
            }
            if(a>q0||b<p0)return false;
            if(a>=p0&&b<=q0)continue;
            ROW(j)if(i!=j&&(a-lo[j]+hi[j]>q0||b-hi[j]+lo[j]<p0)){
                int r=who[i][j];
                auto&v=*L[r];
                auto&D=vals[r];
                int n=0;
                for(int o:D)if(a-lo[j]+v[o][c]<=q0&&b-hi[j]+v[o][c]>=p0)D[n++]=o;
                if(!n)return false;
                if(n<int(D.size())){D.resize(n);changed=true;}
            }
        }
    }while(changed);
    return true;
}

// A necessary graph behind a residual table. Remove cycle labels 0,3.
// No ordering or symmetry of the exterior rows is assumed here.
bool cut_obstruction(){
    if(id!=3 || G[0]!=3 || G[1] || G[2] || G[3] || G[4])return false;
    int left=0,right=0,spent=5;
    ROW(i){
        const auto&r=T[i];
        if(r.k)return false;
        CYCLE(z)spent+=r.w[z];
        if(r.w[4]){
            if(r.m || r.w[1] || r.w[2])return false;
            ++left;
        }else ++right;
    }
    if(!left || !right)return false;
    spent+=left*(left-1)/2+right*(right-1)/2;
    if(2*(70-spent)>=3*4-1)return false;
    cout<<"cut "<<id<<" "<<overlap<<" H=";
    CYCLE(z)cout<<H[z];
    cout<<" W="<<left<<" U="<<right<<" spent="<<spent<<" rows";
    ROW(i)cout<<" "<<I[i];
    cout<<endl;
    return true;
}

void run(){
    if(!early())return;
    Doms D;
    ++stat["read"];
    if(!setup(D))return;
    ++stat["sums"];
    if(!faces(D))return;
    ++stat["faces"];
    if(!branch(D,55))return;
    if(cut_obstruction()){++stat["cut"];return;}
    ++stat["left"];
    cout<<"open "<<id<<" "<<p<<" ";
    for(int x:H)cout<<x;
    for(int x:I)cout<<" "<<x;
    cout<<endl;
}
