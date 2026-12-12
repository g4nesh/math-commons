// Eight switches outside a shared color. Also accepts six for regression tests.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__PCLMUL__) || defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace {
using U=std::uint64_t;
using V=std::uint32_t;
using Row=std::array<U,6>;
struct alignas(64) Tests {V v[48]{};};
int low(U x){return __builtin_ctzll(x);}
int wt(U x){return __builtin_popcountll(x);}
U bit(int j){return U(1)<<j;}
void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}

struct System {
    U lhs[60]{};
    int rhs[60]{};
    bool insert(U mask,int value) {
        while(mask){
            int k=low(mask);
            if(!lhs[k]){
                lhs[k]=mask;
                rhs[k]=value;
                return true;
            }
            mask^=lhs[k];
            value^=rhs[k];
        }
        return value==0;
    }
    U complete(U x,int n) const {
        for(int j=n-1;j>=0;--j)
            if(lhs[j] && (__builtin_parityll(lhs[j]&x)^rhs[j]))x|=bit(j);
        return x;
    }
};

struct Search {
    int p,h,n,size;
    U full,b;
    int width,orientations=0;
    U flip[35]{},back;
    Row stats{};
    U weighted=0;
    U rot(U x,int j) const {
        return ((x<<j)&full)|(x>>(p-j));
    }
    U reverse(U x) const {
        // Reverse the bottom p-1 bits of x>>1, leaving the origin fixed.
        U y=x>>1;
        y=((y&0x5555555555555555ULL)<<1)|((y>>1)&0x5555555555555555ULL);
        y=((y&0x3333333333333333ULL)<<2)|((y>>2)&0x3333333333333333ULL);
        y=((y&0x0f0f0f0f0f0f0f0fULL)<<4)|((y>>4)&0x0f0f0f0f0f0f0f0fULL);
        return (__builtin_bswap64(y)>>(64-p))|(x&1);
    }
    U mul(U x,U y) const {
#ifdef __PCLMUL__
        auto z=_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(y),0);
        U a=_mm_cvtsi128_si64(z),c=_mm_cvtsi128_si64(_mm_srli_si128(z,8));
        return (a&full)^(a>>p)^(c<<(64-p));
#else
        U z=0;
        for(;x;x&=x-1)z^=rot(y,low(x));
        return z;
#endif
    }
    Search(int period,U mask,int count):p(period),h((p+1)/3),n(p/2),size(count),full(bit(p)-1),b(mask){
        need((p==11||p==29||p==53||p==59) && b<=full && (wt(b)==6 || wt(b)==8) && (size==h || size==h-1),"parameters");
        width=wt(b);
        U allowed=b&(b-1);
        for(U x=allowed;x;x=(x-1)&allowed)
            if(wt(x)==width/2)flip[orientations++]=x;
        need(orientations==(width==8?35:10),"sign choices");
        back=reverse(b);
        for(int j=0;j<p;j++)need(reverse(bit(j))==bit((p-j)%p),"reversal");
        int z=1,order=0;
        do{z=(2*z)%p;++order;}while(z!=1);
        need(order==p-1,"primitive factor");
    }
    int corr(U a,U neg,int j) const {
        U pos=a^neg;
        return wt(rot(a,j)&a)-2*(wt(rot(pos,j)&neg)+wt(rot(neg,j)&pos));
    }
    int skew(U e,U a,U neg,int j) const {
        auto cross=[&](int r){return wt(rot(e,r)&a)-2*wt(rot(e,r)&neg);};
        return cross(j)-cross(p-j);
    }
    bool physical(U e,U x,U y) const {
        for(int j=1;j<p;j++){
            int count[3]{};
            for(U f:{x,y}){
                U a[3]={e,f,full^e^f};
                for(int d=0;d<3;d++)for(int i=0;i<3;i++)
                    count[d]+=wt(rot(a[i],j)&a[(i+d)%3]);
            }
            if(count[0]!=2*h-2 || count[1]!=2*h || count[2]!=2*h)return false;
        }
        return true;
    }
    void finish(U e,U neg) {
        Row& r=stats;
        ++r[0];
        U large=full^b^e;
        for(int j=1;j<=n;j++)
            need((skew(e,b,neg,j)-2*wt(rot(e,j)&large))%4==0,"switch parity");
        System sys;
        // At odd large size impose sum +1. At even size impose first sign +.
        int weight=wt(large)/2;
        if(!(wt(large)&1))need(sys.insert(large&-large,0),"first sign");
        need(sys.insert(large,weight&1),"large orientation");
        int goal=2*size-h-1;
        for(int j=1;j<=n;j++){
            int a=3*wt(e&rot(e,j))+corr(b,neg,j)+wt(large&rot(large,j))-goal;
            if(a%2 || !sys.insert(large&(rot(large,j)^rot(large,p-j)),(a/2)&1))return;
            int t=skew(e,large,0,j);
            if(t%2 || !sys.insert(large&(rot(e,j)^rot(e,p-j)),(t/2)&1))return;
        }
        ++r[1];
        U free=large;
        for(int j=0;j<p;j++)if(sys.lhs[j])free^=bit(j);
        for(U y=free;;y=(y-1)&free){
            U q=sys.complete(y,p);
            ++r[2];
            if(wt(q)==weight){
                ++r[3];
                bool ok=true;
                for(int j=1;j<=n && ok;j++){
                    ok=3*wt(e&rot(e,j))+corr(b,neg,j)+corr(large,q,j)==goal;
                    if(skew(e,large,q,j))ok=false;
                }
                if(ok){
                    ++r[4];
                    U x=(b^neg)|(large^q);
                    U z=neg|(large^q);
                    need(physical(e,x,z),"directed differences");
                    ++r[5];
                    std::cout<<"pair "<<p<<" "<<e<<" "<<x<<" "<<z<<std::endl;
                    need(p<53,"physical witness");
                }
            }
            if(!y)break;
        }
    }
    // For kernel elements E the defect at each sign choice N is
    // K(E,B-2N)/2 + E^*(J-E-B) modulo two, packed at positive lags.
    V truncate(U x) const {return V((x>>1)&(bit(n)-1));}
    V polar(U a,U c) const {
        U t=mul(a&c,back);
        return truncate(t^reverse(t));
    }
    Tests defect(U e) const {
        Tests z;
        U lo=0,hi=0;
        for(U x=b;x;x&=x-1){
            U v=rot(e,p-low(x));
            hi^=lo&v;
            lo^=v;
        }
        need(lo==reverse(lo),"kernel");
        U base=hi^reverse(hi)^mul(reverse(e),full^b^e);
        for(int k=0;k<orientations;k++){
            U v=mul(reverse(e),flip[k]);
            z.v[k]=truncate(base^v^reverse(v));
        }
        return z;
    }
    struct Half {
        std::vector<U> words;
        std::vector<Tests> tests;
        Half(int d):words(bit(d)),tests(bit(d)){}
    };
    Half table(int d,const U* basis,U origin) const {
        Half t(d);
        t.words[0]=origin;
        t.tests[0]=defect(origin);
        for(int j=0;j<d;j++){
            U a=basis[j];
            Tests add=defect(a);
            for(U i=0;i<bit(j);i++){
                U v=t.words[i];
                t.words[i+bit(j)]=a^v;
                V delta=polar(a,v);
                for(int k=0;k<orientations;k++)
                    t.tests[i+bit(j)].v[k]=t.tests[i].v[k]^add.v[k]^delta;
            }
        }
        return t;
    }
    void direct(U e){
        for(int k=0;k<orientations;k++){
            int j=1;
            while(j<=n && (skew(e,b,flip[k],j)-2*wt(rot(e,j)&(full^b^e)))%4==0)++j;
            if(j>n)finish(e,flip[k]);
        }
    }
    void match(const Half& a,U i,const Half& c,U j){
        U e=a.words[i]^c.words[j];
        ++weighted;
        V delta=polar(a.words[i],c.words[j]);
        const V* x=a.tests[i].v;
        const V* y=c.tests[j].v;
#ifdef __AVX512F__
        U hits=0;
        for(int k=0;k<orientations;k+=16){
            __m512i v=_mm512_xor_si512(_mm512_load_si512(x+k),_mm512_load_si512(y+k));
            hits|=U(_mm512_cmpeq_epi32_mask(v,_mm512_set1_epi32(delta)))<<k;
        }
        for(hits&=bit(orientations)-1;hits;hits&=hits-1)finish(e,flip[low(hits)]);
#else
        for(int k=0;k<orientations;k++)if((x[k]^y[k])==delta)finish(e,flip[k]);
#endif
    }
    void join(U origin,const U* basis,int d){
        int r=d/2;
        auto a=table(d-r,basis+r,origin);
        auto c=table(r,basis,0);
        for(U i=0;i<a.words.size();i++){
            U j=0;
#ifdef __AVX512VPOPCNTDQ__
            __m512i u=_mm512_set1_epi64(a.words[i]);
            for(;j+8<=c.words.size();j+=8){
                __m512i v=_mm512_xor_si512(u,_mm512_loadu_si512(c.words.data()+j));
                unsigned m=_mm512_cmpeq_epi64_mask(_mm512_popcnt_epi64(v),_mm512_set1_epi64(size));
                for(;m;m&=m-1)match(a,i,c,j+low(m));
            }
#endif
            for(;j<c.words.size();j++)if(wt(a.words[i]^c.words[j])==size)match(a,i,c,j);
        }
    }
    void run(bool slow) {
        U g[30]{};
        for(int j=0;j<n;j++)g[j]=rot(b,j+1)^rot(b,p-1-j);
        System sys;
        bool feasible=true;
        for(U x=b;x;x&=x-1){
            int i=low(x);
            U mask=0;
            for(int j=0;j<n;j++)if(g[j]&bit(i))mask|=bit(j);
            if(!sys.insert(mask,size&1))feasible=false;
        }
        auto image=[&](U v){
            U a=0;
            for(;v;v&=v-1)a^=g[low(v)];
            return a;
        };
        U updates[30]{};
        int dim=0;
        U offset=sys.complete(0,n);
        for(int j=0;j<n;j++)if(!sys.lhs[j]){
            U a=image(sys.complete(bit(j),n)^offset);
            need(a && !(a&b) && !(wt(a)&1) && mul(a,reverse(b))==mul(b,reverse(a)),"generator");
            updates[dim++]=a;
        }
        U total=feasible?bit(dim):0;
        if(feasible){
            U e=image(offset)^((size&1)?full:0);
            need(!(e&b) && (wt(e)&1)==(size&1) && mul(e,reverse(b))==mul(b,reverse(e)),"origin");
            if(slow){
                for(U i=0;i<total;++i){
                    if(i)e^=updates[low(i)];
                    if(wt(e)==size){++weighted;direct(e);}
                }
            }else join(e,updates,dim);
        }
        std::cout<<"done "<<p<<" "<<b<<" "<<size<<" "<<dim<<" "<<total<<" "<<weighted;
        for(U v:stats)std::cout<<" "<<v;
        std::cout<<"\n";
    }
};
}

int main(int argc,char** argv){
    try{
        need(argc>=3,"PERIOD MASK...");
        int period=std::stoi(argv[1]),p=period<0?-period:period;
        need(p==11||p==29||p==53||p==59,"period");
        for(int i=2;i<argc;i++){
            U b=std::stoull(argv[i]);
            for(int e:{(p+1)/3-1,(p+1)/3})
                if(p!=53 || e!=18 || wt(b)==6)Search(p,b,e).run(period<0);
        }
    }catch(const std::exception& e){
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
