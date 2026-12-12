// Enumerate the exceptional all-odd period-53 masks. See quartic-spectrum53.md.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__PCLMUL__) || defined(__VPCLMULQDQ__)
#include <immintrin.h>
#endif

using U=std::uint64_t;
constexpr U J=(U(1)<<53)-1, G=4503599627370493, Gi=5404319552844595,
            V=8674906003128103, Rho=3697175711994157, Rho2=5310023542746835,
            Binit=8211083831434236;
constexpr int L=67108863, Q=1266205;
void need(bool ok) {
    if(!ok) throw std::runtime_error("quartic-spectrum53 check");
}

inline U basic(U x,U y) {
    U z=0;
    for(;x;x&=x-1) {
        int k=__builtin_ctzll(x);
        z^=((y<<k)&J)^(y>>(53-k));
    }
    return z;
}

inline U mul(U a,U b) {
#ifdef __PCLMUL__
    auto v=_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
    U x=_mm_cvtsi128_si64(v),y=_mm_cvtsi128_si64(_mm_srli_si128(v,8));
    return (x&J)^(x>>53)^(y<<11);
#else
    return basic(a,b);
#endif
}

U power(U x,int n) {
    U y=1;
    for(;n;n>>=1,x=mul(x,x)) if(n&1) y=mul(y,x);
    return y;
}

struct Seed {
    U A,B;
    Seed(U a,U b): A(J^a^b), B(mul(Rho2,a)^mul(Rho,b)) {}
    explicit Seed(int i): Seed(mul(Rho2,power(G,i)),mul(Binit,power(Gi,i))) {}
    bool eligible() const {
        return __builtin_popcountll(A)%4==1 && __builtin_popcountll(B)%4==2;
    }
};

int advance(int i) { return (L-4*i%L)%L; }

void plan(bool direct) {
    std::vector<bool> seen(direct?0:L);
    int orbits=0,all=0,pass=0,lift=0;
    U a=Rho2,b=Binit;
    for(int i=0;i<L;i++) {
        if(!direct && i) {
            a=mul(a,G);
            b=mul(b,Gi);
        }
        if(!direct && seen[i]) continue;
        int j=i,n=0;
        do {
            if(!direct) seen[j]=true;
            n++;
            j=advance(j);
        } while(j>i);
        if(j!=i) { need(direct); continue; }
        orbits++;
        all+=n;
        Seed s=direct?Seed(i):Seed(a,b);
        if(!s.eligible()) continue;
        lift+=n;
        pass++;
        std::cout<<i<<'\n';
    }
    need(all==L && orbits==2581112);
    std::cerr<<orbits<<" "<<all<<" "<<pass<<" "<<lift<<"\n";
}

struct Line {
    int i,weight=0,hits=0;
    explicit Line(int idx):i(idx) {}
    void check(int j,U A,U b,U u) {
        weight++;
        U B=mul(b,u);
        if(!(A&B) && __builtin_popcountll(B)==18) {
            hits++;
            std::cout<<"H "<<i<<" "<<j<<" "<<A<<" "<<B<<"\n";
        }
    }
    void done() const {
        std::cout<<"S "<<i<<" "<<Q<<" "<<weight<<" "<<hits<<"\n";
    }
};

void plain(int i,Seed s) {
    Line l(i);
    U u=1;
    for(int j=0;j<Q;j++) {
        U A=basic(s.A,u);
        if(__builtin_popcountll(A)==17) l.check(j,A,1,basic(u,s.B));
        u=basic(u,V);
    }
    need(u==1);
    l.done();
}

constexpr int N=1024;
alignas(64) U table[N+1];
void tiled(int i,Seed s) {
    Line l(i);
    U a=s.A,b=s.B;
    for(int offset=0;offset<Q;offset+=N) {
        int size=offset+N<=Q?N:Q-offset;
        int j=0;
#if defined(__AVX512F__) && defined(__AVX512VPOPCNTDQ__) && defined(__VPCLMULQDQ__)
        __m512i va=_mm512_set1_epi64(a);
        for(;j+8<=size;j+=8) {
            __m512i t=_mm512_load_si512(table+j);
            auto even=_mm512_clmulepi64_epi128(va,t,0x00);
            auto odd=_mm512_clmulepi64_epi128(va,t,0x10);
            auto lo=_mm512_permutex2var_epi64(even,_mm512_setr_epi64(0,8,2,10,4,12,6,14),odd);
            auto hi=_mm512_permutex2var_epi64(even,_mm512_setr_epi64(1,9,3,11,5,13,7,15),odd);
#ifdef __AVX512VBMI2__
            auto upper=_mm512_shrdi_epi64(lo,hi,53);
#else
            auto upper=_mm512_xor_si512(_mm512_srli_epi64(lo,53),_mm512_slli_epi64(hi,11));
#endif
            auto mask=_mm512_xor_si512(_mm512_and_si512(lo,_mm512_set1_epi64(J)),upper);
            unsigned good=_mm512_cmpeq_epi64_mask(_mm512_popcnt_epi64(mask),_mm512_set1_epi64(17));
            for(;good;good&=good-1) {
                int r=j+__builtin_ctz(good);
                l.check(offset+r,mul(a,table[r]),b,table[r]);
            }
        }
#endif
        for(;j<size;j++) {
            U A=mul(a,table[j]);
            if(__builtin_popcountll(A)==17) l.check(offset+j,A,b,table[j]);
        }
        a=mul(a,table[size]);
        b=mul(b,table[size]);
    }
    need(a==s.A && b==s.B);
    l.done();
}

int main(int argc,char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    need(argc<=2);
    std::string op=argc==1?"--scan":argv[1];
    need(mul(G,Gi)==1 && power(G,L)==1 && power(V,Q)==1);
    for(int p:{3,2731,8191}) need(power(G,L/p)!=1);
    for(int p:{5,157,1613}) need(power(V,Q/p)!=1);
    if(op=="--plan" || op=="--direct") {
        plan(op=="--direct");
        return 0;
    }
    need(op=="--plain" || op=="--scan");
    table[0]=1;
    for(int j=1;j<=N;j++) table[j]=mul(table[j-1],V);
    int i,prev=-1;
    while(std::cin>>i) {
        need(i>=0 && i<L && i>prev);
        prev=i;
        Seed s(i);
        need(s.eligible());
        if(op=="--plain") plain(i,s);
        else tiled(i,s);
    }
    need(std::cin.eof() && prev>=0);
}
