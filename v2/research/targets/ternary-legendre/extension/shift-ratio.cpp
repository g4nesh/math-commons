// Periods 53 and 59. Ratios of the two primitive evaluations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <stdexcept>
#include <vector>
#if defined(__BMI2__) || defined(__AVX512F__)
#include <immintrin.h>
#endif
using U=std::uint64_t;
using I=std::int64_t;
#ifdef PERIOD53
constexpr int P=53;
#else
constexpr int P=59;
#endif
#ifdef MAJORITY
static_assert(P==59);
constexpr int W=20;
#else
constexpr int W=P/3;
#endif
constexpr int ERROR_BOUND=W==20 ? 80 : 78;
constexpr U J=(U(1)<<P)-1;
#if defined(ORDER_LIST)
constexpr int ORDER_COUNT=P==53 ? 202 : 4;
U graph[ORDER_COUNT];
#elif defined(PERIOD53)
constexpr U graph[5]={6887180205622392,1183040520326390,8981981161183744,
                      3350153753536010,2526864980240442};
#else
constexpr U graph[3]={539929810981275630,385659912259913130,128469691799003448};
#endif
constexpr I S=I(1)<<36;
using Wide=__int128;
void need(bool x) {if(!x) throw std::runtime_error("shift ratio");}
inline U bit(int j){return U(1)<<j;}
inline U rotate(U x,int j) {return ((x<<j)&J)^(x>>(P-j));}
inline U first(U x) {return x&-x;}
int wt(U x){return __builtin_popcountll(x);}
inline unsigned project(U mask,U value) {
#ifdef __BMI2__
    return _pext_u64(value,mask);
#else
    unsigned out=0;
    for(unsigned i=0;mask;++i,mask&=mask-1)
        if(value&first(mask)) out|=1u<<i;
    return out;
#endif
}

struct Pair {
    I x=0,y=0;
    Pair& operator+=(Pair other) {x+=other.x; y+=other.y; return *this;}
    Pair operator-(Pair other) const {return {x-other.x,y-other.y};}
};
Pair w[2][P][P];
void waves(){
    Pair t[(3*P)];
    for(auto& v:t) need(bool(std::cin>>v.x>>v.y));
    for(int j=0;j<P;j++) for(int k=1;k<P;k++) {
        int z=3*j*k%(3*P);
        w[0][k][j]=t[z]-t[(z+2*P)%(3*P)];
        w[1][k][j]=t[(z+P)%(3*P)]-t[(z+2*P)%(3*P)];
    }
}

struct Entry {U a,b;};
using List=std::vector<Entry>;

struct Search {
    int mode,h,l,r,m;
    U visits=0,projected=0,disjoint=0,balanced=0,hash=0,survivors=0;
    U col[P],discard[P]={};
    List heads,mid[W+1],tail[W+1];
    std::vector<U> avec,bvec;
    std::vector<unsigned> offset,start;
    Search(int mode_,int h_,int r_,int m_):mode(mode_),h(h_),l(P-r_-h_),r(r_),m(m_) {
        need(0<=mode && mode<int(sizeof(graph)/sizeof(*graph)) && 14<=h && h<=20 && 21<=r && r<=25 && 1<=m && m<=std::min(h,W));
        for(int i=0;i<P;i++) col[i]=rotate(graph[mode],i);
        prefix(0,0,0,0);
        middle(0,0,0,0);
        suffix(0,0,0,0);
    }

    // Every nonempty proper prefix contains strictly more than its mean number of ones.
    void prefix(int i,int t,U x,U y) {
        if(t>m || t+h-i<m || (i && P*t<=W*i)) return;
        if(i==h) {heads.push_back({x,y});return;}
        prefix(i+1,t,x,y);
        prefix(i+1,t+1,x|bit(i),y^col[i]);
    }
    void middle(int i,int t,U x,U y) {
        if(m+t>W || P*(m+t)<=W*(h+i)) return;
        if(i==l) {mid[W-m-t].push_back({x,y});return;}
        middle(i+1,t,x,y);
        middle(i+1,t+1,x|bit(i+h),y^col[i+h]);
    }
    void suffix(int i,int t,U x,U y) {
        if(t>W-m || (i && P*t>=W*i))return;
        if(i==r) {tail[t].push_back({x,y});return;}
        suffix(i+1,t,x,y);
        suffix(i+1,t+1,x|bit(P-1-i),y^col[P-1-i]);
    }
    void check(U A,U B) {
        disjoint++;
        if(wt(B)!=P/3+1)return;
        balanced++;
        hash+=A*(B+1);
        for(int k=1;k<P;k++) {
            Pair z;
            for(U x=A;x;x&=x-1) z+=w[0][k][__builtin_ctzll(x)];
            for(U y=B;y;y&=y-1) z+=w[1][k][__builtin_ctzll(y)];
            Wide norm=Wide(z.x)*z.x+Wide(z.y)*z.y;
            if(norm>Wide(2*(P+1)+12)*S*S+2*ERROR_BOUND*12*S+ERROR_BOUND*ERROR_BOUND) {discard[k]++;return;}
        }
        survivors++;
        std::cout<<"H "<<A<<" "<<B<<"\n";
    }

    inline void compare(U a,U b,unsigned lo,unsigned hi) {
        projected+=hi-lo;
#ifdef __AVX512F__
        __m512i va=_mm512_set1_epi64(a),vb=_mm512_set1_epi64(b);
        for(unsigned i=lo;i<hi;i+=8) {
            auto x=_mm512_or_si512(va,_mm512_loadu_si512(&avec[i]));
            auto y=_mm512_xor_si512(vb,_mm512_loadu_si512(&bvec[i]));
            unsigned mask=_mm512_testn_epi64_mask(x,y);
            if(hi-i<8)mask&=(1u<<(hi-i))-1;
            for(;mask;mask&=mask-1) {
                unsigned j=i+__builtin_ctz(mask);
                check(a|avec[j],b^bvec[j]);
            }
        }
#else
        for(unsigned i=lo;i<hi;i++)
            if(!((a|avec[i])&(b^bvec[i]))) check(a|avec[i],b^bvec[i]);
#endif
    }

    void run(unsigned begin,unsigned n) {
        unsigned end=std::min<unsigned>(heads.size(),begin+n);
        need(begin<=end);
        for(int t=0;t<=W;t++) {
            const auto& left=mid[t];
            const auto& right=tail[t];
            if(left.empty() || right.empty())continue;
            visits+=U(end-begin)*left.size()*right.size();
            // Extra head constraints below the cost of four entries per bin
            // can be checked economically in the final intersections instead.
            int width=std::min(m,std::max(0,29-__builtin_clz(unsigned(right.size()))));
            unsigned bins=1u<<width;
            offset.resize(bins+1);
            start.resize(bins+1);
            avec.resize(right.size()+8);
            bvec.resize(right.size()+8);
            for(unsigned z=begin;z<end;z++) {
                auto mark=heads[z];
                U bits=mark.a;
                for(int j=width;j<m;j++) bits&=bits-1;
                std::fill(start.begin(),start.end(),0);
                for(auto x:right) ++start[1+project(bits,x.b)];
                for(unsigned j=0;j<bins;j++) start[j+1]+=start[j];
                offset=start;
                for(auto x:right) {
                    auto i=offset[project(bits,x.b)]++;
                    avec[i]=x.a;
                    bvec[i]=x.b;
                }
                for(auto x:left) {
                    U a=mark.a|x.a,b=mark.b^x.b;
                    unsigned code=project(bits,b);
                    compare(a,b,start[code],start[code+1]);
                }
            }
        }
        std::cout<<"R";
        for(auto x:discard) std::cout<<" "<<x;
        std::cout<<"\nS "<<mode<<" "<<h<<" "<<r<<" "<<m<<" "<<begin<<" "<<end<<" "<<heads.size()
                 <<" "<<visits<<" "<<projected<<" "<<disjoint<<" "<<balanced<<" "<<hash<<" "<<survivors<<"\n";
    }
};

int main(int argc,char** argv) {
    need(argc==7);
    int mode=std::stoi(argv[1]);
#ifdef ORDER_LIST
    need(mode>=0 && mode<ORDER_COUNT);
    need(bool(std::cin>>graph[mode]) && graph[mode]<J && wt(graph[mode])==(P==53 ? 26 : 30));
#endif
    waves();
    Search s(mode,std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]));
    s.run(std::stoul(argv[5]),std::stoul(argv[6]));
}
