// Shared color E, six additional agreements (mode C) or six switches (mode S).
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __PCLMUL__
#include <immintrin.h>
#endif

namespace {
using U=std::uint64_t;
using Row=std::array<U,7>;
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
    int sites[6];
    Row stats[2]{};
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
        need((p==11||p==29||p==53||p==59) && b<=full && wt(b)==6 && (size==h || size==h-1),"parameters");
        U x=b;
        for(int j=0;j<6;j++,x&=x-1)sites[j]=low(x);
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
    void finish(int mode,U e,U neg) {
        Row& r=stats[mode];
        ++r[0];
        U large=full^b^e;
        // The test leading here uses only the second bit of the skew.
        for(int j=1;j<=n;++j){
            int k=skew(e,b,neg,j);
            int rhs=mode?2*(wt(rot(e,j)&large)%2):0;
            need((k-rhs)%4==0,"parity filter");
            if(!mode && k)return;
        }
        ++r[1];
        System sys;
        // At odd large size impose sum +1. At even size impose first sign +.
        int weight=wt(large)/2;
        if(!(wt(large)&1))need(sys.insert(large&-large,0),"first sign");
        need(sys.insert(large,weight&1),"large orientation");
        int goal=2*size-h-1;
        for(int j=1;j<=n;j++){
            int a=3*wt(e&rot(e,j))+corr(b,neg,j)+wt(large&rot(large,j))-goal;
            if(a%2 || !sys.insert(large&(rot(large,j)^rot(large,p-j)),(a/2)&1))return;
            if(mode){
                int t=skew(e,large,0,j);
                if(t%2 || !sys.insert(large&(rot(e,j)^rot(e,p-j)),(t/2)&1))return;
            }
        }
        ++r[2];
        U free=large;
        for(int j=0;j<p;j++)if(sys.lhs[j])free^=bit(j);
        for(U y=free;;y=(y-1)&free){
            U q=sys.complete(y,p);
            ++r[3];
            if(wt(q)==weight){
                ++r[4];
                bool ok=true;
                for(int j=1;j<=n && ok;j++){
                    ok=3*wt(e&rot(e,j))+corr(b,neg,j)+corr(large,q,j)==goal;
                    if(mode && skew(e,large,q,j))ok=false;
                }
                if(ok){
                    ++r[5];
                    U x=(b^neg)|(large^q);
                    U z=mode?neg|(large^q):(b^neg)|q;
                    need(physical(e,x,z),"directed differences");
                    ++r[6];
                    std::cout<<"pair "<<mode<<" "<<e<<" "<<x<<" "<<z<<std::endl;
                    need(p<53,"physical witness");
                }
            }
            if(!y)break;
        }
    }
    void mark(U e) {
        ++weighted;
        U lo=0,hi=0,r[6];
        for(int j=0;j<6;j++){
            U x=rot(e,p-sites[j]);
            hi^=lo&x;
            lo^=x;
            r[j]=x^reverse(x);
        }
        U half=hi^reverse(hi);
        U sw=half^lo^mul(e,reverse(e))^((size&1)?full:0);
        // Three negatives. Name the least site of B positive.
        for(int i=1;i<4;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<6;k++){
            U triple=r[i]^r[j]^r[k];
            if(triple!=half && triple!=sw)continue;
            U neg=bit(sites[i])|bit(sites[j])|bit(sites[k]);
            if(triple==half)finish(0,e,neg);
            if(triple==sw)finish(1,e,neg);
        }
    }
    void run() {
        U g[30]{};
        for(int j=0;j<n;j++)g[j]=rot(b,j+1)^rot(b,p-1-j);
        System sys;
        bool feasible=true;
        for(int i:sites){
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
            if(wt(e)==size)mark(e);
            for(U i=1;i<total;++i){
                e^=updates[low(i)];
                if(wt(e)==size)mark(e);
            }
        }
        std::cout<<"done "<<p<<" "<<b<<" "<<size<<" "<<dim<<" "<<total<<" "<<weighted;
        for(auto& r:stats)for(U v:r)std::cout<<" "<<v;
        std::cout<<std::endl;
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc>=3,"PERIOD MASK...");
        int p=std::stoi(argv[1]);
        need(p==11||p==29||p==53||p==59,"period");
        for(int i=2;i<argc;i++)
            for(int e:{(p+1)/3-1,(p+1)/3})Search(p,std::stoull(argv[i]),e).run();
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
