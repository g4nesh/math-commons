// Weight-18 packets, four norm-one cosets per iteration. The generated
// header is the unmodified reference source up to (but excluding) main.
#include "lift-core.hpp"
#include <immintrin.h>

namespace {
using V=__m512i;
V repeat(U x) {return _mm512_set1_epi64(x);}
V times(V x,V y) {
    V z=_mm512_clmulepi64_epi128(x,y,0);
    V high=_mm512_bsrli_epi128(z,8);
    return z^_mm512_srli_epi64(z,59)^_mm512_slli_epi64(high,5);
}

template<int N> struct Batch {
    Search& s;
    struct Site {
        V low,high;
        V ca[N],cb[N];
    };
    Site sites[41];
    V checks[23],wanted[23];

    explicit Batch(Search& packet):s(packet) {
        require(s.p==59 && s.nfree==41 && s.inverse_generator && !s.zero &&
                s.options.size()==N && s.nsyndrome<=23,"weight-18 packet");
        auto neg=[](U x,int j) {return repeat(0-((x>>j)&1));};
        for (int j=0;j<41;++j) {
            Site& r=sites[j];
            r.low=repeat(s.low_forms[j]);
            r.high=repeat(s.high_forms[j]);
            for (int h=0;h<N;++h) {
                Word c=s.base^s.options[h];
                r.ca[h]=neg(c.a,j);
                r.cb[h]=neg(c.b,j);
            }
        }
        for (int j=0;j<s.nsyndrome;++j) {
            checks[j]=repeat(s.low_forms[41+j]);
            wanted[j]=~neg(s.base.a,41+j);
        }
    }
    void emit(V x,const V* flags) {
        alignas(64) U inverses[8],valid[N][8];
        _mm512_store_si512(inverses,x);
        for (int h=0;h<N;++h) _mm512_store_si512(valid[h],flags[h]);
        for (int k=0;k<8;k+=2) for (int h=0;h<N;++h)
            for (U bits=valid[h][k];bits;bits&=bits-1) {
                Word w=s.point(inverses[k],__builtin_ctzll(bits))^s.options[h];
                require((w.a|w.b)==s.freemask,"invalid free digit");
                s.physical(w);
            }
    }
    void run(U limit) {
        V all=_mm512_maskz_set1_epi64(0x55,s.all);
        U count=std::min(limit,s.order/59);
        alignas(64) U start[8]{};
        U step=1;
        for (int k=0;k<8;k+=2) {
            start[k]=step;
            step=s.polynomial_product(step,s.inverse_generator);
        }
        V x=_mm512_load_si512(start),factor=repeat(step),total=_mm512_setzero_si512();
        for (U i=0;i<count/4;++i) {
            V ok=all;
            for (int j=0;j<s.nsyndrome;++j) ok&=times(x,checks[j])^wanted[j];
            total+=_mm512_popcnt_epi64(ok);
            V flags[N];
            for (auto& f:flags) f=ok;
            V alive=ok;
            for (int j=0;j<41 && _mm512_test_epi64_mask(alive,alive);++j) {
                const auto& r=sites[j];
                V a=times(x,r.low),b=times(x,r.high);
                alive=_mm512_setzero_si512();
                for (int h=0;h<N;++h) {
                    flags[h]&=(a^r.ca[h])|(b^r.cb[h]);
                    alive|=flags[h];
                }
            }
            if (_mm512_test_epi64_mask(alive,alive)) emit(x,flags);
            x=all&times(x,factor);
        }
        s.consistent+=_mm512_reduce_add_epi64(total);
        s.phases+=59*(count/4)*4;
        U next=static_cast<U>(_mm_cvtsi128_si64(_mm512_castsi512_si128(x)));
        for (U i=0;i<count%4;++i) {
            s.coset(next);
            next=s.polynomial_product(next,s.inverse_generator);
            s.phases+=59;
        }
        require(s.phases==count*59,"phase count");
        if (s.phases==s.order) require(weight(next)==1 || weight(next^s.all)==1,"coset closure");
    }
};
}

int main(int argc,char** argv) {
    try {
        require(argc>=2 && argc<=4,"use PACKET [LIMIT] or PACKET --cyclic [LIMIT]");
        std::ifstream in(argv[1]);
        require(bool(in),"packet not found");
        Search s(in);
        if (argc>=3 && std::string(argv[2])=="--cyclic") {
            U limit=argc==4?std::stoull(argv[3]):s.order;
            if (s.p==59 && s.nfree==41 && !s.zero && s.kernel_rank<=2) {
                if (s.kernel_rank==0) Batch<1>(s).run(limit);
                else if (s.kernel_rank==1) Batch<2>(s).run(limit);
                else Batch<4>(s).run(limit);
            } else s.run_cyclic(limit);
        } else {
            require(argc<=3,"unknown mode");
            s.run(argc==3?std::stoull(argv[2]):s.order);
        }
        std::cout<<"complete "<<s.p<<" phases "<<s.phases<<" expected "<<(s.zero?1:s.order)
                 <<" kernel "<<s.options.size()<<" consistent "<<s.consistent
                 <<" nonzero "<<s.raw<<" balanced "<<s.balanced<<" exact "<<s.exact<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
