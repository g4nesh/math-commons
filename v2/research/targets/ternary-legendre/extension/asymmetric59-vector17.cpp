// Four cyclic cosets per iteration for period-59 weight-17 packets.
// lift-core.hpp is the unmodified prefix of asymmetric59-lift.cpp before main.
#include "lift-core.hpp"
#include <immintrin.h>

namespace {
using V=__m512i;
V splat(U x) {return _mm512_set1_epi64(x);}
V times(V x,V y) {
    // Each 128-bit lane contains one 59-bit polynomial in its low half.
    // Only the low 59 bits of the result are used by the caller.
    V z=_mm512_clmulepi64_epi128(x,y,0);
    V high=_mm512_bsrli_epi128(z,8);
    return z^_mm512_srli_epi64(z,59)^_mm512_slli_epi64(high,5);
}
struct Form {
    V form,constant,delta;
    void init(U f,U c,U d,int j) {
        form=splat(f);
        constant=splat(0-((c>>j)&1));
        delta=splat(0-((d>>j)&1));
    }
    V eval(V x) const {return times(x,form)^constant;}
};
struct Worker {
    Search& s;
    Form a[64],b[42];
    explicit Worker(Search& packet):s(packet) {
        require(s.p==59 && s.nfree==42 && s.inverse_generator && !s.zero &&
                (s.kernel_rank==0 || s.kernel_rank==1),"weight-17 packet");
        Word d=s.options.back();
        for (int j=0;j<64;++j) a[j].init(s.low_forms[j],s.base.a,d.a,j);
        for (int j=0;j<42;++j) b[j].init(s.high_forms[j],s.base.b,d.b,j);
    }
    void emit(V x,V left,V right) {
        alignas(64) U inverses[8],valid[2][8];
        _mm512_store_si512(inverses,x);
        _mm512_store_si512(valid[0],left);
        _mm512_store_si512(valid[1],right);
        for (int k=0;k<8;k+=2) {
            for (int h=0;h<=s.kernel_rank;++h) {
                U bits=valid[h][k];
                while (bits) {
                    int j=__builtin_ctzll(bits);
                    bits&=bits-1;
                    Word w=s.point(inverses[k],j)^s.options[h];
                    require((w.a|w.b)==s.freemask,"point disagrees");
                    s.physical(w);
                }
            }
        }
    }
    template<bool two> void run(U limit) {
        const V all=_mm512_maskz_set1_epi64(0x55,s.all);
        U count=std::min(limit,s.order/59);
        alignas(64) U init[8]{};
        U step=1;
        for (int k=0;k<8;k+=2) {
            init[k]=step;
            step=s.polynomial_product(step,s.inverse_generator);
        }
        V x=_mm512_load_si512(init),factor=splat(step);
        V consistent=_mm512_setzero_si512();
        for (U i=0;i<count/4;++i) {
            V ok=all;
            for (int j=42;j<42+s.nsyndrome;++j) ok&=~a[j].eval(x);
            consistent+=_mm512_popcnt_epi64(ok);
            V left=ok,right=two?ok:_mm512_setzero_si512();
            int j=0;
            for (;j<42;++j) {
                V low=a[j].eval(x),high=b[j].eval(x);
                left&=low|high;
                if constexpr (two) right&=(low^a[j].delta)|(high^b[j].delta);
                V alive=left|right;
                if (!_mm512_test_epi64_mask(alive,alive)) break;
            }
            if (j==42) emit(x,left,right);
            x=all&times(x,factor);
        }
        s.consistent+=_mm512_reduce_add_epi64(consistent);
        s.phases+=59*(count/4)*4;
        U next=static_cast<U>(_mm_cvtsi128_si64(_mm512_castsi512_si128(x)));
        for (U i=0;i<count%4;++i) {
            s.coset(next);
            next=s.polynomial_product(next,s.inverse_generator);
            s.phases+=59;
        }
        require(s.phases==count*59,"wrong phase count");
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
            if (s.p==59 && s.nfree==42 && !s.zero && s.kernel_rank<=1) {
                Worker z(s);
                if (s.kernel_rank) z.run<true>(limit);
                else z.run<false>(limit);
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
