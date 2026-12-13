// Two exceptional quartets and one exceptional pair.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using vec=vector<int>;
using Row=array<int,16>;
int bit(int x){return 1<<x;}
int pc(int m){return __builtin_popcount(unsigned(m));}
int first(int m){assert(m);return __builtin_ctz(unsigned(m));}
int second(int m){return first(m&(m-1));}
int choose2(int x){return x*(x-1)/2;}
#define EACH(i,m) for(int _##i=(m),i;_##i && ((i=first(_##i)),true);_##i&=_##i-1)
int k,a,b,c,s,g,A,B,U;
int subset=0;
bool twice;
int core[65536],raw[65536];
int shorties,rare;
const int V=65535;
Row N;
vec E;
map<string,long long> counts;
void layouts();

bool matching(int i, int cols,int need){
    if(!need)return true;
    if(a-i<need || pc(cols)<need)return false;
    EACH(j,N[i]&cols)if(matching(i+1,cols^bit(j),need-1))return true;
    return matching(i+1,cols,need);
}
void candidate(){
    if(!matching(0,B,s))return;
    ++counts["mat"];
    E.clear();
    shorties=rare=0;
    for(int i=0;i<16;++i)if(pc(N[i])<6+k)return;
    for(int i=0;i<a;i++)EACH(j,N[i]&B){
        E.push_back(bit(i)|bit(j));
        int L=N[i]&N[j];
        raw[E.back()]=pc(L);
        // A simple even link contains a cycle. Remove vertices of degree below two.
        for(int old=0;old!=L;){
            old=L;
            EACH(v,old)if(pc(N[v]&L)<2)L^=bit(v);
        }
        int h=pc(L);
        core[E.back()]=h;
        if(h<3){
            if(twice || raw[E.back()]<2 || ++rare>1)return;
        }
        shorties+=h<=3;
    }
    if(shorties>9)return;
    ++counts["links"];
    layouts();
}

vector<vec> partitions(int sum,int length,int cap){
    vector<vec> all;
    if(!sum)all.push_back({});
    else if(length)for(int h=(sum+length-1)/length;h<=min(sum,cap);++h){
        for(vec v:partitions(sum-h,length-1,h)){
            v.insert(v.begin(),h);
            all.push_back(v);
        }
    }
    return all;
}
vec X,Y,R;
void extend(int i,int tied,int weak){
    if(i==int(X.size())){candidate();return;}
    int need=0,allowed=0;
    for(int j=0;j<int(Y.size());j++){
        if(R[j]>0 && Y[j]+X[i]>=s-int(!twice))allowed|=bit(j);
        if(R[j]==int(X.size())-i)need|=bit(j);
    }
    if(pc(allowed)<X[i] || (need&~allowed))return;
    int prev=i?(N[i-1]&B)>>a:0;
    for(int row=allowed;row;row=(row-1)&allowed){
        if(pc(row)!=X[i] || (need&~row) || (tied&row&~(row<<1)))continue;
        if(i && X[i]==X[i-1] && row!=prev && !(prev&bit(first(row^prev))))continue;
        int w=weak;
        EACH(j,row)w+=X[i]+Y[j]<=s;
        if(w>(twice?9:5))continue;
        N[i]|=row<<a;
        EACH(j,row){N[j+a]|=bit(i); --R[j];}
        extend(i+1,tied&~(row^(row<<1)),w);
        EACH(j,row){N[j+a]^=bit(i); ++R[j];}
        N[i]^=row<<a;
    }
}
void matrices(){
    A=bit(a)-1;B=(bit(a+b)-1)^A;U=V^A^B;
    for(int i=0;i<16;++i)N[i]=((i<a?A:i<a+b?B:V)|U)^bit(i);
    auto left=partitions(c,a,b),right=partitions(c,b,a);
    for(auto &x:left)for(auto &y:right){
        if(int(x.size())<s || int(y.size())<s || (a==b && x>y))continue;
        if(x.front()+y.back()<s-int(!twice) || y.front()+x.back()<s-int(!twice))continue;
        int t=0;
        for(int j=0;j<s;++j)t+=x[j]+y[j];
        if(t<s*(s+1)-4-int(twice))continue;
        
        X=x;Y=R=y;
        int ties=0;
        for(int j=1;j<int(y.size());++j)if(y[j]==y[j-1])ties|=bit(j);
        extend(0,ties,0);
    }
}
int run(int side,int lo,int hi){
    k=side;s=5-k;
    for(a=4;a<=(16-k)/2;++a){
        b=16-k-a;
        if(choose2(a)+choose2(b)+15*k+s>70+4*k+hi)continue;
        for(c=s*(s+1)/2-2;;++c){
            g=choose2(a)+choose2(b)+c+15*k-70-4*k;
            if(g>hi)break;
            if(g<lo)continue;
            counts.clear();
            matrices();
            
            assert(!counts.count("pass"));
            cout<<k<<" "<<a<<" "<<b<<" "<<c<<" "<<g;
            for(auto &[name,n]:counts)cout<<" "<<name<<"="<<n;
            cout<<endl;
        }
    }
    return 0;
}
int main(int argc,char**argv){
    assert(argc==6);
    subset=stoi(argv[5]);
    assert(subset>=0 && subset<=2);
    twice=stoi(argv[4]);
    return run(stoi(argv[1]),stoi(argv[2]),stoi(argv[3]));
}


struct Link{
    int e;
    vec fixed,free,possible;
};
vector<Link> order;
int Q,P;
set<int> missing;
bool in(int x,int y){return (x&y)==x;}
int base[65536],extraSlot[65536],needed;
bool live[65536];
int pick[65536],W[65536],coef[65536];
int negs(int e){return in(e,Q)+int(twice && in(e,P));}
int two(int e){return !twice && in(e,P);}
int value(int t){return t==Q?-1:t==P?(twice?-1:2):1;}
Row bal;

bool any_deficit(int rem){
    int deficit=0;
    for(int i=0;i<16;i++)if(bal[i]<0){
        if(-bal[i]>rem)return true;
        deficit-=bal[i];
    }
    return deficit>2*rem;
}
bool local_test(int avail,int rem);
bool always(int e){return core[e]<=3&&!in(e,Q)&&!in(e,P);}
void visit(int z,int avail,int rem);

void branch(int z,int avail,int rem,int i,int p,int n){
    const auto &L=order[z];
    int e=L.e;
    int neg=negs(e),pos=two(e),zero=live[e];
    int left=int(L.free.size())-i;
    if((p&~L.possible[i]) || pc(p)>2*left || (!pos && n+left<3) || n>(zero?0:4*(1+int(avail>0)))+2+2*neg-2*pos)return;
    if(left){
        int r=L.free[i],t=e|r;
        if(t!=Q && (t!=P || !twice)){
            pick[t]=0;
            branch(z,avail,rem,i+1,p,n);
        }
        if(t==P && !twice)return;
        pick[t]=1;
        branch(z,avail,rem,i+1,p^r,n+1);
        pick[t]=0;
        return;
    }
    if(p)return;
    int signed_total=n-2*neg+2*pos;
    int w=(signed_total+1)/4, bval=4*w-signed_total;
    if(bval>1 || zero!=(w==0) || w>2 || (w>1 && !avail))return;
    int cost=bval==1||bval==-2;
    if(cost>rem || rem-cost<needed-extraSlot[e])return;
    int fee=2*w+bval-1+2*zero-base[e];
    needed-=extraSlot[e];
    int x=first(e),y=second(e);
    bal[x]-=fee;bal[y]-=fee;
    W[e]=w;coef[e]=bval;
    if(!any_deficit(rem-cost-needed))visit(z+1,avail-(w==2),rem-cost);
    bal[x]+=fee;bal[y]+=fee;
    needed+=extraSlot[e];
}
struct Pattern { int mask,n; };
map<int,vector<Pattern>> cacheL[32];
void makeList(const Link&L,vector<Pattern>&res,int i,int p,int mask,int n){
    if((p&~L.possible[i])||n>14)return;
    if(i==int(L.free.size())){
        if(!p)res.push_back({mask,n});
        return;
    }
    makeList(L,res,i+1,p,mask,n);
    makeList(L,res,i+1,p^L.free[i],mask|bit(i),n+1);
}
void fast(int z,int avail,int rem,int p,int n){
    auto &L=order[z];
    int e=L.e,neg=negs(e),pos=two(e),zero=live[e];
    int need=0,ban=0;
    if(neg||pos)for(int j=0;j<int(L.free.size());++j){
        int t=e|L.free[j];
        if(t==Q || (twice && t==P))need|=bit(j);
        if(!twice && t==P)ban|=bit(j);
    }
    auto [it,fresh]=cacheL[z].try_emplace(p);
    if(fresh)makeList(L,it->second,0,p,0,0);
    for(auto [mask,h]:it->second){
        if((mask&need)!=need || (mask&ban))continue;
        int signed_total=n+h-2*neg+2*pos;
        int w=(signed_total+1)/4,bval=4*w-signed_total;
        if(bval>1 || zero!=(w==0) || w>2 || (w>1 && !avail))continue;
        int cost=bval==1||bval==-2;
        if(rem-cost<needed-extraSlot[e])continue;
        int fee=2*w+bval-1+2*zero-base[e];
        int x=first(e),y=second(e);
        bal[x]-=fee;bal[y]-=fee;needed-=extraSlot[e];
        W[e]=w;coef[e]=bval;
        if(!any_deficit(rem-cost-needed)){
            EACH(j,mask)pick[e|L.free[j]]=1;
            visit(z+1,avail-(w==2),rem-cost);
            EACH(j,mask)pick[e|L.free[j]]=0;
        }
        needed+=extraSlot[e];bal[x]+=fee;bal[y]+=fee;
    }
}
void visit(int z,int avail,int rem){
    if(z==int(order.size())){
        ++counts["mix"];
        if(local_test(avail,rem))++counts["pass"];
        return;
    }
    auto &L=order[z];
    int parity=0,n=0;
    for(int p:L.fixed)if(pick[L.e|p]){parity^=p;n++;}
    if(L.free.size()<=17)fast(z,avail,rem,parity,n);
    else branch(z,avail,rem,0,parity,n);
}

void build_order(){
    vector<Link> work;
    order.clear();
    for(int e:E){
        int L=N[first(e)]&N[second(e)];
        Link f{e,{},{},{}};
        EACH(i,L)EACH(j,N[i]&L)if(i<j)f.free.push_back(bit(i)|bit(j));
        work.push_back(f);
    }
    while(!work.empty()){
        auto m=min_element(work.begin(),work.end(),[](const Link& x,const Link& y){
            return x.free.size()<y.free.size();
        });
        int e=m->e;
        // Spanning forest last. Tree membership then follows by parity.
        vec back,front;Row comp{};
        for(int j=0;j<16;++j)comp[j]=bit(j);
        for(int r:m->free){
            int x=first(r),y=second(r);
            if(comp[x]==comp[y])front.push_back(r);
            else {
                back.push_back(r);
                int t=comp[x]|comp[y];
                EACH(v,t)comp[v]=t;
            }
        }
        front.insert(front.end(),back.rbegin(),back.rend());
        m->free=front;
        m->possible.assign(front.size()+1,0);
        for(int i=int(front.size())-1;i>=0;--i)m->possible[i]=m->possible[i+1]|front[i];
        cacheL[order.size()].clear();
        order.push_back(*m);
        work.erase(m);
        for(auto &l:work){
            vec now;
            for(int p:l.free){
                if(in(e,p|l.e))l.fixed.push_back(p);
                else now.push_back(p);
            }
            l.free=now;
        }
    }
}


bool supports(int avail,int need){
    // The exceptional pair can be absent from the missing set.
    int used=0;
    for(int e:missing)if(two(e))used=e;
    for(int m=0;m<=int(missing.size());++m){
        int marked=m?*next(missing.begin(),m-1):0;
        if((marked && need) || (used && marked!=used))continue;
        int count[2]={},inside[2]={};
        bool ok=true;
        for(int z=0;z<=int(twice);++z){
            int v=z?P:Q,w=z?Q:P;
            int adj=V;
            EACH(i,v)adj&=N[i];
            int total=0,ordinary=0;
            for(int e:missing)if(in(e,v)){
                ++total;
                if(e!=marked && negs(e)==1)ordinary|=e;
            }
            inside[z]=max(0,total-3+int(bool(v&U))-int(twice && pc(Q&P)==3));
            if(!twice && pc(Q&P)==3)inside[z]=max(0,total-2+int(bool(v&U)));
            if(ordinary && (!adj || (!(adj&~U) && avail<=inside[z])))ok=false;
            EACH(i,ordinary){
                if((bit(i)&w)&&(adj&w))continue;
                int deg=0;
                for(int e:missing)if(e!=marked && in(e,v) && (bit(i)&e) && negs(e)==1)++deg;
                if(deg>=2)++count[z];
            }
            if(inside[z]+count[z]>avail+int(!marked&&!need))ok=false;
        }
        if(!ok)continue;
        if(count[0]+count[1]-int(count[0]*count[1]>0)>avail+int(!marked&&!need))continue;
        return true;
    }
    return false;
}
extern int level[65536];
struct Clique{
    int q,mask,n,common,low;
};
int idx[65536],okmiss[65536],near[16],twins[16],shortmask,badmask;
vector<Clique> all;
bool cross(int e){return (e&A)&&(e&B);}
int banCount(int x,int y){
    int n=0;
    EACH(i,x)if(pc(near[i]&x)>=2 && !(bit(i)&y))++n;
    return n;
}
void test(int z,int need){
    int avail=z-g;
    int t=twice && pc(Q&P)==3;
    if(subset==2){
        int T=Q&P;
        EACH(i,T)if((near[i]&T)!=(T^bit(i)))return;
    }
    int q0=0,p0=0;
    for(int e:missing){
        q0+=in(e,Q);p0+=in(e,P);
        int T=e|(near[first(e)]&near[second(e)]);
        if(T!=e && (!t || T!=(P&Q)))return;
    }
    if(q0>3+t+avail-int(bool(Q&U)))return;
    if(twice && p0>3+t+avail-int(bool(P&U)))return;
    int overlap=P&Q;
    if(!twice && pc(overlap)==3 && q0>2+avail-int(bool(Q&U)))return;
    if(twice){
        int x=banCount(Q,P),y=banCount(P,Q);
        if(x+y-int(x*y>0)>avail+2)return;
    }
    if(!twice){
        // Charge light vertices in P outside Q. Possible degree exceptions
        // are relaxed before the exceptional pair position is chosen.
        int fail=0,active=0,cover=0;
        bool paid=false;
        for(int e:missing)paid|=two(e);
        if(!avail && ((P&~Q)&U))return;
        EACH(i,P&~Q&~U){
            int d=pc(N[i]);
            if(d!=12){
                if(paid && !near[i])++cover;
                ++fail;
                if(d<10 || (d>13 && !near[i]))++active;
            }
        }
        if(fail>2+2*avail || active>2*avail || cover>2*avail)return;
        if(paid && !avail){
            EACH(x,Q&~P)if(pc(near[x])>=2)return;
        }
    }
    if(z>=2 && !supports(avail,need))return;
    if(!avail || (twice && avail<=1)){
        int forced=need;
        for(int e:missing)if(two(e))++forced;
        for(int v:{Q,P}){
            if(v==P && !twice)continue;
            int adj=V;
            EACH(i,v)adj&=N[i];
            if(!avail)adj&=~U;
            if(!adj)for(int e:missing)if(in(e,v)&&negs(e)==1)++forced;
        }
        if(forced>1)return;
    }
    for(int i=0;i<16;++i)bal[i]=12+(bit(i)==U?12:0)-pc(N[i])+2*pc((bit(i)&(Q|P))?near[i]:0);
    needed=0;
    for(int e:E){
        int fee=0;
        live[e]=missing.count(e);
        if(!live[e] && !two(e))fee=max(0,5-core[e]);
        // A doubled missing link consumes a slot but may refund one.
        if(live[e] && two(e))fee=-1;
        if(live[e] && negs(e)==2 && core[e]==3)fee=2;
        extraSlot[e]=always(e) || (live[e] && (two(e) || (negs(e)==2 && core[e]==3)));
        needed+=extraSlot[e];
        base[e]=fee;
        bal[first(e)]-=fee;bal[second(e)]-=fee;
    }
    if(needed>1 || any_deficit(1-needed))return;
    ++counts["place"];
    if(order.empty())build_order();
    visit(0,avail,1);
}
void place(const Clique&u,const Clique&v){
    Q=u.q;P=v.q;
    if(subset && pc(Q&P)!=3)return;
    if(P==Q || (twice && !v.low && Q>P))return;
    if(twice && g>1 && (!u.common || !v.common)){
        int shared=choose2(pc(Q&P));
        if(!u.common && !v.common && g>shared+1)return;
        if(!u.common && g>v.n+1)return;
        if(!v.common && g>u.n+1)return;
    }
    if(u.n+(twice?v.n:min(1,v.n))<g)return;
    if(!twice && g>u.n && !v.n)return;
    int extra=pc(shortmask&~(u.mask|v.mask));
    if(extra>1 || (badmask & ~(twice?0:v.mask)))return;
    // Put Q first among identical closed neighborhoods, then P.
    EACH(x,P)if(twins[x]&~P&(bit(x)&Q?Q:~Q))return;

    int need=extra;
    vec opt;int force=0,exclusive=0;
    EACH(i,Q|P)EACH(j,(Q|P)&~U)if(j<i && bit(i)!=U){
        int e=bit(i)|bit(j);
        int a=negs(e),b=two(e);
        if(!a&&!b)continue;
        bool must=cross(e) && ((a && !b && core[e]<5) || core[e]<3 || (b && raw[e]<4));
        if(!okmiss[e] || (a&&b)){
            if(must)return;
            continue;
        }
        if(must)force|=bit(opt.size());
        if(b)exclusive|=bit(opt.size());
        opt.push_back(e);
    }
    if(int(opt.size())<g)return;
    for(int mask=force;mask<bit(opt.size());mask=(mask+1)|force){
        if(pc(mask)<g || pc(mask&exclusive)+need>1)continue;
        int used=need+pc(mask&exclusive);
        bool no=false;
        missing.clear();
        EACH(i,Q|P)near[i]=0;
        EACH(x,mask){
            int e=opt[x];
            if(negs(e)==1 && !(in(e,Q)?u.common:v.common))++used;
            if(used>1){no=true;break;}
            near[first(e)]|=bit(second(e));
            near[second(e)]|=bit(first(e));
            missing.insert(e);
        }
        if(no)continue;
        test(pc(mask),need);
    }
}
void layouts(){
    shortmask=badmask=0;
    for(int i=0;i<c;++i){
        int e=E[i];
        idx[e]=bit(i);
        if(core[e]<=3)shortmask|=bit(i);
        if(core[e]<3)badmask|=bit(i);
    }
    all.clear();order.clear();
    for(int i=0;i<16;++i){
        near[i]=twins[i]=0;
        for(int j=0;j<i;++j){
            int e=bit(i)|bit(j);
            okmiss[e]=((N[i]|N[j])==V && !(e&U));
            if(!cross(e)&&(N[i]|bit(i))==(N[j]|bit(j))&&!(e&U))twins[i]|=bit(j);
            W[e]=0;
            for(int r=0;r<j;++r)level[e|bit(r)]=0;
        }
    }
    for(int i=0;i<16;++i)EACH(j,N[i])if(i<j)
      EACH(r,N[i]&N[j])if(j<r)EACH(t,N[i]&N[j]&N[r])if(r<t){
        int q=bit(i)|bit(j)|bit(r)|bit(t);
        if(subset==2){
            bool maybe=false;
            EACH(v,q){
                int S=q^bit(v);
                bool ok=!(S&U);
                EACH(x,S)EACH(y,S)if(x<y&&!okmiss[bit(x)|bit(y)])ok=false;
                if(ok)maybe=true;
            }
            if(!maybe)continue;
        }
        int n=0,mask=0,low=0;
        EACH(x,q){
            if(twins[x]&~q)low=1;
            EACH(y,q)if(x<y){
                int e=bit(x)|bit(y);
                if(cross(e))mask|=idx[e];
                n+=okmiss[e];
            }
        }
        int common=N[i]&N[j]&N[r]&N[t];
        if(twice){
            bool possible=true;
            EACH(j,mask)if(core[E[j]]<5 && !okmiss[E[j]])possible=false;
            if(!possible)continue;
        }
        all.push_back({q,mask,n,common,low});
    }
    vector<Clique> group[7];
    for(const auto &v:all)group[v.n].push_back(v);
    for(const auto &u:all)if(!u.low && u.n+(twice?4:1)>=g && pc(shortmask&~u.mask)<=5)
        for(int j=max(0,g-u.n);j<=6;++j)for(const auto &v:group[j])place(u,v);
}

inline int weight(int e){
    if((e&A)&&(e&B))return W[e];
    return missing.count(e)?0:1;
}
int degree(int triple){
    int val=0;
    EACH(x,V^triple){
        int pos=bit(x)|triple;
        val+=(pick[pos] || pos==P)?value(pos):0;
    }
    assert(val%2==0);
    return val/2;
}
int level[65536];
bool post(int,int);
bool local_test(int avail,int rem){
    for(int e:E){
        int x=first(e),y=second(e);
        EACH(t,N[x]&N[y]){
            int l=level[e|bit(t)]=degree(e|bit(t));
            int v=-2-int(bit(t)==U)+W[e]+weight(bit(t)|bit(x))+weight(bit(t)|bit(y))-l;
            if(v>1 || v+avail< -1)return false;
        }
    }
    ++counts["triple"];
    EACH(i,A)EACH(j,A)if(i<j)EACH(r,B)EACH(t,B)if(r<t){
        int p=bit(i)|bit(j),q=bit(r)|bit(t);
        int v=-3+weight(p)+weight(q)+W[bit(i)|bit(r)]+W[bit(i)|bit(t)]
          +W[bit(j)|bit(r)]+W[bit(j)|bit(t)];
        int f=p|q;
        if(pick[f] || f==P)v+=value(f);
        EACH(l,f)v-=level[f^bit(l)];
        if(v>1 || v+avail< -1)return false;
    }
    ++counts["two"];
    return post(avail,rem);
}
// Triangle completion with prescribed degrees and pair parities.
using Mask=uint64_t;
Mask edge(int i,int j){
    assert(i!=j && i<10 && j<10);
    return Mask(1)<<(choose2(max(i,j))+min(i,j));
}
map<pair<vec,Mask>,bool> memo;
bool feasible(vec d,Mask P);
bool subgraph(vec &d,Mask P,int left,int i,int j,int p){
    int n=d.size();
    if(left<0 || pc(p)>2*left)return false;
    if(!left)return p==0 && feasible(d,P);
    if(i+1>=n)return false;
    if(j>=n)return !(p&bit(i)) && subgraph(d,P,left,i+1,i+2,p);
    if(d[i] && d[j]){
        --d[i];--d[j];
        bool ok=subgraph(d,P^edge(i,j),left-1,i,j+1,p^bit(i)^bit(j));
        ++d[i];++d[j];
        if(ok)return true;
    }
    return subgraph(d,P,left,i,j+1,p);
}
bool feasible(vec d,Mask P){
    int n=d.size(),sum=0;
    if(!n)return P==0;
    int t=min_element(d.begin(),d.end())-d.begin();
    for(int x:d)sum+=x;
    if(d[t]<0 || sum%3 || *max_element(d.begin(),d.end())*3>sum ||
        __builtin_popcountll(P)>sum)return false;
    if(!sum)return true;
    auto key=make_pair(d,P);
    auto it=memo.find(key);
    if(it!=memo.end())return it->second;
    int need=d[t],p=0;
    Mask q=0;
    d.erase(d.begin()+t);
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(P&edge(i,j)){
        if(t==i)p|=bit(j);
        else if(t==j)p|=bit(i-1);
        else q^=edge(i-(i>t),j-(j>t));
    }
    bool ok=subgraph(d,q,need,0,1,p);
    if(memo.size()<250000)memo.emplace(move(key),ok);
    return ok;
}
struct Choice{ int f,h,r,d; };
vector<Choice> dom[65536];
vec mixed;
bool domains(int avail,int rem){
    mixed.clear();
    for(auto &L:order)for(int f:L.free)if(pick[L.e|f])mixed.push_back(L.e|f);
    bool inside=!(Q&A) || !(Q&B);
    if(inside)mixed.push_back(Q);
    if(twice && (!(P&A)||!(P&B)))mixed.push_back(P);
    for(int i=0;i<16;++i){
        int D=(bit(i)==U?V:((bit(i)&A)?A:B)|U)^bit(i);
        int lo=0,hi=0;
        EACH(j,D){
            int e=bit(i)|bit(j);
            if(i<j){
                int n=0,p=0;
                for(int X:mixed)if(in(e,X)){++n;p^=X^e;}
                int side=(bit(i)&A?A:B)|U;
                if(p&~side)return false;
                int rmax=choose2(pc(side)-2);
                auto &o=dom[e];o.clear();
                int zero=missing.count(e);
                for(int inc=0;inc<=min(avail,zero?0:1+int(bool(e&U)));++inc)
                for(int coef=-2;coef<=1;coef++){
                    int w=1-zero+inc,fee=2*inc+coef+1;
                    int exc=coef==-2 || coef==1;
                    if(zero && coef>=0 && negs(e)<2)continue;
                    if(exc>rem || min(bal[i],bal[j])<fee-(rem-exc))continue;
                    int d=4*w-coef+2*negs(e)-2*two(e)-n;
                    if(d<0 || d>rmax || pc(p)>2*d || (!p && d && d<3))continue;
                    o.push_back({fee,inc,exc,d});
                }
                if(o.empty())return false;
            }
            int l=20,u=-20;
            for(auto t:dom[e]){l=min(l,t.f);u=max(u,t.f);}
            lo+=l;hi+=u;
        }
        if(lo>bal[i] || hi<bal[i] || bal[i]>pc(D)+2*avail+rem)return false;
    }
    return true;
}
using Money=array<int,3>;
using Bag=set<Money>;
Bag side(int X,int z,int avail,int rem,int target=-100){
    vector<int> L;
    EACH(v,X)L.push_back(v);
    Mask P=0;
    for(int t:mixed)if(t&bit(z)){
        int x=t&X;
        if(pc(x)==3){ // only the internal negative quartet
            assert(t==Q || t==::P);
        }
        for(int i=0;i<int(L.size());++i)if(x&bit(L[i]))
        for(int j=0;j<i;++j)if(x&bit(L[j]))P^=edge(i,j);
    }
    Bag out;vec d;
    function<void(int,int,int,int)> rec=[&](int i,int fee,int inc,int exc){
        if(target!=-100 && !out.empty())return;
        int want=target!=-100?target:bal[z];
        if(fee-(rem-exc)>want)return;
        if(target!=-100 && fee+int(L.size())-i+2*(avail-inc)+(rem-exc)<target)return;
        if(i==int(L.size())){
            if(target!=-100 && fee!=target)return;
            Money key{fee,inc,exc};
            if(!out.count(key)&&feasible(d,P))out.insert(key);
            return;
        }
        for(auto t:dom[bit(z)|bit(L[i])]){
            if(inc+t.h>avail || exc+t.r>rem)continue;
            d.push_back(t.d);
            rec(i+1,fee+t.f,inc+t.h,exc+t.r);
            d.pop_back();
        }
    };
    rec(0,0,0,0);
    return out;
}
bool center(int z,int avail,int rem){
    if(bit(z)!=U){
        int X=(((bit(z)&A)?A:B)|U)^bit(z);
        for(auto t:side(X,z,avail,rem,bal[z]))if(t[0]==bal[z])return true;
        return false;
    }
    auto L=side(A,z,avail,rem);
    if(L.empty())return false;
    for(auto x:L)if(!side(B,z,avail-x[1],rem-x[2],bal[z]-x[0]).empty())return true;
    return false;
}
// Joint test of the remaining internal fees. Only invoked after individual centers pass.
vec interior;
bool compatible(int avail,int rem){
    bool changed;
    do{
        changed=false;
        // For each vertex or the entire graph, test sums of fees, increments and tags.
        for(int v=0;v<=16;++v){
            vec list;
            int low[3]={},high[3]={};
            vector<Money> lo,hi;
            for(int e:interior)if(v==16 || (e&bit(v))){
                list.push_back(e);
                Money L{99,99,99},H{-99,-99,-99};
                for(auto t:dom[e]){
                    Money y{t.f,t.h,t.r};
                    for(int i=0;i<3;++i){
                        L[i]=min(L[i],y[i]); H[i]=max(H[i],y[i]);
                    }
                }
                for(int i=0;i<3;++i){low[i]+=L[i];high[i]+=H[i];}
                lo.push_back(L);hi.push_back(H);
            }
            int target=0;
            if(v==16){
                for(int x:bal)target+=x;
                if(target%2)return false;
                target/=2;
            }else target=bal[v];
            int lower[]={target,0,v==16?rem:0},upper[]={target,avail,rem};
            for(int j=0;j<int(list.size());++j){
                auto &D=dom[list[j]];
                vector<Choice> T;
                for(auto x:D){
                    Money y{x.f,x.h,x.r};
                    bool good=true;
                    for(int i=0;i<3;++i)
                        if(low[i]+y[i]-lo[j][i]>upper[i] || high[i]+y[i]-hi[j][i]<lower[i])good=false;
                    if(good)T.push_back(x);
                }
                if(T.empty())return false;
                if(T.size()<D.size()){D=T;changed=true;}
            }
        }
        // For mixed triples with flag, the two unknown weights must fit jointly.
        if(k)for(int e:E)for(int r:{first(e),second(e)}){
            auto &D=dom[bit(r)|U];
            vector<Choice> T;
            for(auto x:D)for(auto y:dom[(e^bit(r))|U])
                if(x.h+y.h<=avail && x.r+y.r<=rem &&
                    abs(-1+W[e]+x.h+y.h-level[e|U])<=1){
                    T.push_back(x);break;
                }
            if(T.empty())return false;
            if(T.size()<D.size()){D=T;changed=true;}
        }
    }while(changed);
    return true;
}
bool joint(int avail,int rem,int depth){
    if(!compatible(avail,rem))return false;
    int t=0;
    for(int e:interior)if(dom[e].size()>1 && (e&U) && (e&Q))t=e;
    if(!t)for(int e:interior)if(dom[e].size()>1 && (e&U))t=e;
    if(!depth || !t){
        EACH(z,V)if(!center(z,avail,rem))return false;
        return true;
    }
    auto original=dom[t];
    vector<vector<Choice>> backup;
    for(int e:interior)backup.push_back(dom[e]);
    for(auto x:original){
        dom[t]={x};
        if(joint(avail,rem,depth-1))return true;
        for(int i=0;i<int(interior.size());++i)dom[interior[i]]=backup[i];
    }
    return false;
}
bool post(int avail,int rem){
    if(!domains(avail,rem))return false;
    ++counts["domains"];
    EACH(z,(Q|P)&~U)if(!center(z,avail,rem))return false;
    ++counts["core"];
    if(k && !center(15,avail,rem))return false;
    ++counts["flag"];
    EACH(z,V&~(Q|P|U))if(!center(z,avail,rem))return false;
    ++counts["all"];
    interior.clear();
    for(int i=0;i<16;++i)for(int j=0;j<i;++j)if(i<a || j>=a || bit(i)==U)interior.push_back(bit(i)|bit(j));
    if(!joint(avail,rem,15))return false;
    cout<<"P "<<a<<" "<<b<<" "<<c<<" "<<Q<<" "<<P<<" "<<avail<<" "<<rem<<" "<<missing.size();
    for(int e:missing)cout<<" "<<e;
    for(int i:bal)cout<<" "<<i;
    for(int i=0;i<a;++i)cout<<" "<<(N[i]&B);
    for(int e:E)cout<<" "<<W[e]<<" "<<coef[e];
    for(auto &L:order)for(int f:L.free)if(pick[L.e|f])cout<<" "<<(L.e|f);
    cout<<"\n";
    return true;
}
