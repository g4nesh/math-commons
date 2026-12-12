// Odd block of five or seven sites outside a shared color.
// Traverse the disjoint binary masks, then solve for the signs on the complement.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef __PCLMUL__
#include <immintrin.h>
#endif

namespace {
using U=std::uint64_t;
int low(U x){return __builtin_ctzll(x);}
int wt(U x){return __builtin_popcountll(x);}
U bit(int j){return U(1)<<j;}
void require(bool b,const char* s){if(!b)throw std::runtime_error(s);}

struct Linear {
    U lead[60]{},basis[60]{};
    U constant=0;
    int dim=0;
    bool add(U a,int t){
        U b=a|(U(t&1)<<63);
        while((a=b&~bit(63))){
            int j=63-__builtin_clzll(a);
            if(!lead[j]){lead[j]=b;return true;}
            b^=lead[j];
        }
        return b==0;
    }
    U lift(U x) const {
        for(int j=0;j<60;j++)if(lead[j] && __builtin_parityll(x&lead[j]))x^=bit(j);
        return x&~bit(63);
    }
    void solve(U variables){
        constant=lift(bit(63));
        for(U m=variables;m;m&=m-1){
            int i=low(m);
            if(!lead[i])basis[dim++]=lift(bit(i));
        }
    }
};

struct Odd {
    int p,h,n,k,sites[7]{};
    U b,ring,at_weight=0;
    std::array<U,7> count[2]{};
    Odd(int length,U block):p(length),h((p+1)/3),n(p/2),k(wt(block)),b(block),ring(bit(p)-1){
        require((k==5||k==7)&&b<=ring,"block");
        int order=0,j=1;
        do{j=j*2%p;order++;}while(j!=1);
        require(order==p-1,"primitive factor");
        U m=b;
        for(int i=0;i<k;i++,m&=m-1)sites[i]=low(m);
    }
    U rot(U x,int j) const {return ((x<<j)&ring)|(x>>(p-j));}
    U rev(U x) const {
        U y=x>>1;
        y=((y&0x5555555555555555ULL)<<1)|((y>>1)&0x5555555555555555ULL);
        y=((y&0x3333333333333333ULL)<<2)|((y>>2)&0x3333333333333333ULL);
        y=((y&0x0f0f0f0f0f0f0f0fULL)<<4)|((y>>4)&0x0f0f0f0f0f0f0f0fULL);
        return (__builtin_bswap64(y)>>(64-p))|(x&1);
    }
    U norm(U e,U f) const {
#ifdef __PCLMUL__
        auto z=_mm_clmulepi64_si128(_mm_cvtsi64_si128(e),_mm_cvtsi64_si128(f),0);
        U a=_mm_cvtsi128_si64(z),c=_mm_cvtsi128_si64(_mm_srli_si128(z,8));
        return (a&ring)^(a>>p)^(c<<(64-p));
#else
        U a=0;
        for(U m=e;m;m&=m-1)a^=rot(f,low(m));
        return a;
#endif
    }
    int correlation(U m,U neg,int j) const {
        U common=rot(m,j)&m;
        return wt(common)-2*wt(common&(neg^rot(neg,j)));
    }
    int skew(U e,U m,U neg,int j) const {
        U a=rot(e,j)&m,d=rot(e,p-j)&m;
        return wt(a)-wt(d)-2*(wt(a&neg)-wt(d&neg));
    }
    bool exact(U e,U x,U y) const {
        for(int j=1;j<p;j++){
            int d[3]{};
            for(U f:{x,y}){
                U word[3]={e,f,ring^e^f};
                for(int i=0;i<3;i++){
                    U a=rot(word[i],j);
                    for(int t=0;t<3;t++)d[t]+=wt(a&word[(i+t)%3]);
                }
            }
            if(d[0]!=2*h-2 || d[1]!=2*h || d[2]!=2*h)return false;
        }
        return true;
    }
    void signs(int mode,U e,U neg){
        auto& r=count[mode];
        ++r[0];
        U l=ring^b^e;
        for(int j=1;j<=n;j++){
            int v=skew(e,b,neg,j);
            require((v-2*mode*wt(rot(e,j)&l))%4==0,"small sign parity");
            if(!mode && v)return;
        }
        ++r[1];
        int weight=wt(l)/2;
        Linear z;
        require(z.add(l&-l,0)&&z.add(l,weight),"sign normalization");
        for(int j=1;j<=n;j++){
            int v=3*wt(e&rot(e,j))+correlation(b,neg,j)+wt(l&rot(l,j))-(h-1);
            if(v%2 || !z.add(l&(rot(l,j)^rot(l,p-j)),v/2))return;
            if(mode){
                int u=skew(e,l,0,j);
                if(u%2 || !z.add(l&(rot(e,j)^rot(e,p-j)),u/2))return;
            }
        }
        ++r[2];
        z.solve(l);
        r[3]+=bit(z.dim);
        U q=z.constant;
        for(U i=0;i<bit(z.dim);i++){
            if(i)q^=z.basis[low(i)];
            if(wt(q)!=weight)continue;
            ++r[4];
            U x=(b^neg)|(l^q),y=mode?neg|(l^q):(b^neg)|q;
            if(!exact(e,x,y))continue;
            ++r[5];
            for(int j=1;j<=n;j++){
                require(3*wt(e&rot(e,j))+correlation(b,neg,j)+correlation(l,q,j)==h-1,"real");
                require(!mode || skew(e,l,q,j)==0,"skew");
            }
            ++r[6];
            std::cout<<"pair "<<mode<<" "<<e<<" "<<x<<" "<<y<<std::endl;
            require(p<53,"pending witness");
        }
    }
    template<int K>void weighted(U e){
        ++at_weight;
        U f=rev(e),lo=0,hi=0,r[K];
        // r[i] records both directed overlaps at the ith site, modulo two.
        for(int i=0;i<K;i++){
            U t=rot(e,p-sites[i]);
            hi^=t&lo;
            lo^=t;
            r[i]=t^rot(f,sites[i]);
        }
        U target=hi^rev(hi),sw=target^lo^norm(e,f);
        auto check=[&](U v,U m){
            if(v==target)signs(0,e,m);
            if(v==sw)signs(1,e,m);
        };
        for(int i=1;i<K;i++)for(int j=0;j<i;j++){
            U t=r[i]^r[j];
            U pair=bit(sites[i])|bit(sites[j]);
            if constexpr(K==5)check(t,pair);
            else for(int s=0;s<j;s++)check(t^r[s],pair|bit(sites[s]));
        }
    }
    template<int K>void run(){
        require(K==k,"wrong block size");
        // Direct elimination on E, with no quotient generators.
        Linear z;
        for(int j=1;j<=n;j++)require(z.add(rot(b,j)^rot(b,p-j),0),"phase");
        for(int i=0;i<k;i++)require(z.add(bit(sites[i]),0),"forbidden sites");
        require(z.add(ring,0),"parity");
        z.solve(ring);
        require(!z.constant && z.dim<=n,"binary dimension");
        U e=0;
        for(U i=1;i<bit(z.dim);i++){
            e^=z.basis[low(i)];
            if(wt(e)==h)weighted<K>(e);
        }
        std::cout<<"done "<<p<<" "<<b<<" "<<z.dim<<" "<<bit(z.dim)<<" "<<at_weight;
        for(auto& row:count)for(U x:row)std::cout<<" "<<x;
        std::cout<<std::endl;
    }
};
}

int main(int argc,char**argv){
    try{
        require(argc>=3,"PERIOD MASK...");
        int p=std::stoi(argv[1]);
        require(p==11||p==29||p==53||p==59,"period");
        for(int i=2;i<argc;i++){
            Odd job(p,std::stoull(argv[i]));
            if(job.k==5)job.run<5>();
            else job.run<7>();
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    return 0;
}
