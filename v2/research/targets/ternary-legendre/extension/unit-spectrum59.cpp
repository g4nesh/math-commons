// Full binary-reduced Hermitian norm one at period 59. See unit-spectrum59.md.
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
constexpr U J=(U(1)<<59)-1, G=127310043841608951, V=263177918849245551,
            Rho=420134283961986372, Rho2=156326468341437114;
constexpr int L=178956971, Q=9099507, Size=(Q+1)/2;
constexpr U Center=5629356;
void need(bool ok) {
    if(!ok) throw std::runtime_error("unit-spectrum59 check");
}

inline U basic(U x,U y) {
    U z=0;
    for(;x;x&=x-1) {
        int k=__builtin_ctzll(x);
        z^=((y<<k)&J)^(y>>(59-k));
    }
    return z;
}

inline U mul(U a,U b) {
#ifdef __PCLMUL__
    auto v=_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
    U x=_mm_cvtsi128_si64(v),y=_mm_cvtsi128_si64(_mm_srli_si128(v,8));
    return (x&J)^(x>>59)^(y<<5);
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
    explicit Seed(U t):A(1^t),B(Rho2^mul(Rho,t)) {}
    explicit Seed(int i):Seed(power(G,i)) {}
    bool eligible() const {
        return __builtin_popcountll(A)%4==0 && __builtin_popcountll(B)%4==0;
    }
};
int advance(int i) {return 2*i%L;}

void plan(bool direct) {
    std::vector<bool> seen(direct?0:L);
    int orbits=0,all=0,pass=0;
    U a=1;
    for(int i=1;i<L;i++) {
        if(!direct) a=mul(a,G);
        if(!direct && seen[i]) continue;
        int j=i,n=0;
        do {
            if(!direct) seen[j]=true;
            n++;
            j=advance(j);
        } while(j>i);
        if(j!=i) { need(direct); continue; }
        need(n==58);
        orbits++;
        all+=n;
        Seed s=direct?Seed(i):Seed(a);
        if(!s.eligible()) continue;
        pass++;
        std::cout<<i<<'\n';
    }
    need(all==L-1 && orbits==3085465);
    std::cerr<<orbits<<" "<<all<<" "<<pass<<"\n";
}

inline bool allowed(U a) {
    int w=__builtin_popcountll(a);
    return w==20 || w==40;
}

struct Line {
    int i,weight=0,hits=0;
    explicit Line(int idx):i(idx) {}
    void check(int j,U A,U b,U u) {
        weight++;
        U B=mul(b,u);
        if(!allowed(B)) return;
        int x=__builtin_popcountll(A),y=__builtin_popcountll(B);
        need(x==20 || x==40);
        if(__builtin_popcountll(A^B)+x+y==80 && x+y<=60) {
            hits++;
            // Output the actual first two masks, undoing the deficient complement.
            std::cout<<"H "<<i<<" "<<j<<" "<<(x==40?A^J:A)<<" "<<(y==40?B^J:B)<<"\n";
        }
    }
    void done(int size) const {
        std::cout<<"S "<<i<<" "<<size<<" "<<weight<<" "<<hits<<"\n";
    }
};

void plain(int i,Seed s,bool full) {
    Line l(i);
    int size=full?Q:Size;
    U first=full?1:power(V,Center*i%Q),u=first;
    for(int j=0;j<size;j++) {
        U A=basic(s.A,u);
        if(allowed(A)) l.check(j,A,1,basic(u,s.B));
        u=basic(u,V);
    }
    need(u==(full?1:mul(first,power(V,Size))));
    l.done(size);
}

constexpr int N=1024;
alignas(64) U table[N+1];
void tiled(int i,Seed s) {
    Line l(i);
    U start=power(V,Center*i%Q);
    U a=mul(s.A,start),b=mul(s.B,start);
    for(int offset=0;offset<Size;offset+=N) {
        int size=offset+N<=Size?N:Size-offset;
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
            auto upper=_mm512_shrdi_epi64(lo,hi,59);
#else
            auto upper=_mm512_xor_si512(_mm512_srli_epi64(lo,59),_mm512_slli_epi64(hi,5));
#endif
            auto mask=_mm512_xor_si512(_mm512_and_si512(lo,_mm512_set1_epi64(J)),upper);
            auto count=_mm512_popcnt_epi64(mask);
            unsigned good=_mm512_cmpeq_epi64_mask(count,_mm512_set1_epi64(20))|
                          _mm512_cmpeq_epi64_mask(count,_mm512_set1_epi64(40));
            for(;good;good&=good-1) {
                int r=j+__builtin_ctz(good);
                l.check(offset+r,mul(a,table[r]),b,table[r]);
            }
        }
#endif
        for(;j<size;j++) {
            U A=mul(a,table[j]);
            if(allowed(A)) l.check(offset+j,A,b,table[j]);
        }
        a=mul(a,table[size]);
        b=mul(b,table[size]);
    }
    U last=mul(start,power(V,Size));
    need(a==mul(s.A,last) && b==mul(s.B,last));
    l.done(Size);
}

int main(int argc,char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    need(argc<=2);
    std::string op=argc==1?"--scan":argv[1];
    need(mul(Rho,Rho2)==1 && mul(Rho,Rho)==Rho2 && power(G,L)==1 && power(V,Q)==1);
    for(int p:{59,3033169}) need(power(G,L/p)!=1);
    for(int p:{3,3033169}) need(power(V,Q/p)!=1);
    if(op=="--plan" || op=="--direct") {
        plan(op=="--direct");
        return 0;
    }
    need(op=="--plain" || op=="--full" || op=="--scan");
    need((118*Center+3)%Q==0);
    table[0]=1;
    for(int j=1;j<=N;j++) table[j]=mul(table[j-1],V);
    int i,prev=-1;
    while(std::cin>>i) {
        need(i>0 && i<L && i>prev);
        prev=i;
        Seed s(i);
        need(s.eligible());
        if(op!="--scan") plain(i,s,op=="--full");
        else tiled(i,s);
    }
    need(std::cin.eof() && prev>=0);
}
