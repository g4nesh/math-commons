// Simultaneous scan of an inclusion and a one-site substitution.
// The two lists split the compressed positions, with no forbidden boundary.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef __AVX512BW__
#include <immintrin.h>
#endif

using Bits=std::uint64_t;
using Wide=std::int64_t;
using Lane=std::array<std::int16_t,64>;
constexpr int Q=1<<22, S=512;
struct Point {
    int x,y;
    Point operator+(Point b) const { return {x+b.x,y+b.y}; }
};
Point root[60],rotated[60],step[60][60];
int p,h,m,limit;

void prepare() {
    int r=0;
    while(r*r<2*h*S*S)++r;
    limit=(r+S+3)*(r+S+3);
    for(int j=0;j<p;j++) {
        auto& a=root[j];
        auto& b=rotated[j];
        if(!(std::cin>>a.x>>a.y>>b.x>>b.y))throw std::runtime_error("missing coordinates");
        for(int x:{a.x,a.y,b.x,b.y})
            if(x < -Q || x > Q)throw std::runtime_error("coordinate range");
    }
    for(int k=1;k<p;k++)
        for(int j=0;j<p-2;j++)
            step[k][j]=root[k*j%p]+rotated[k*(j+1)%p];
}

struct List {
    std::vector<Bits> mask;
    std::vector<Lane> sums;
    List(int width,int size,int offset,bool anchor) {
        if(size<0 || size>width || width>20)throw std::runtime_error("list size");
        std::vector<int> choose(width,0);
        std::fill(choose.end()-size,choose.end(),1);
        do {
            Bits a=0;
            int base=offset;
            for(int i=0;i<width;i++)
                if(choose[i])a|=Bits(1)<<(i+base++);
            mask.push_back(a);
            Lane v{};
            for(int j=0;j<m;j++) {
                int k=m+1+j;
                Point b=anchor?root[p-k]:Point{0,0};
                for(Bits t=a;t;t&=t-1)b=b+step[k][__builtin_ctzll(t)];
                v[2*j]=b.x/(Q/S);
                v[2*j+1]=b.y/(Q/S);
            }
            sums.push_back(v);
        } while(std::next_permutation(choose.begin(),choose.end()));
    }
};

// Any candidate in either test must have |B| <= sqrt(2h)+1 at each k.
inline bool may_pass(const Lane& a,const Lane& b) {
#ifdef __AVX512BW__
    const auto bound=_mm512_set1_epi32(limit);
    for(int lane:{0,32}) {
        auto s=_mm512_add_epi16(_mm512_loadu_si512(a.data()+lane),
                                 _mm512_loadu_si512(b.data()+lane));
        if(_mm512_cmpgt_epi32_mask(_mm512_madd_epi16(s,s),bound))return false;
    }
#else
    for(int j=0;j<2*m;j+=2) {
        int x=a[j]+b[j],y=a[j+1]+b[j+1];
        if(x*x+y*y>limit)return false;
    }
#endif
    return true;
}

bool inside(Point b) {
    Wide x=std::max(0,std::max(b.x,-b.x)-2*h);
    Wide y=std::max(0,std::max(b.y,-b.y)-2*h);
    return x*x+y*y<=Wide(2*h)*Q*Q;
}

Wide broad=0,inclusions=0,substitutions=0;
void check(Bits a) {
    ++broad;
    bool inc=true;
    Bits sites=((Bits(1)<<(p-1))-1)&~(a|(a<<1)|Bits(1));
    for(int j=0;j<p-1 && (inc||sites);j++) {
        int k=(j+m)%(p-1)+1;
        Point b{0,0};
        for(Bits t=a;t;t&=t-1)b=b+step[k][__builtin_ctzll(t)];
        inc=inc && inside(b+rotated[p-k]);
        b=b+root[p-k];
        for(Bits t=sites;t;t&=t-1) {
            int v=__builtin_ctzll(t);
            if(!inside(b+rotated[k*v%p]))sites-=Bits(1)<<v;
        }
    }
    if(inc||sites) {
        std::cout<<"pass "<<a<<" "<<inc<<" "<<sites<<"\n";
        inclusions+=inc;
        substitutions+=__builtin_popcountll(sites);
    }
}

int main(int argc,char** argv) {
    if(argc!=5)return 1;
    p=std::stoi(argv[1]);
    int a=std::stoi(argv[2]);
    int start=std::stoi(argv[3]),end=std::stoi(argv[4]);
    if(p<5 || p>59 || p%6!=5)return 2;
    h=(p+1)/3;
    m=(p-1)/2;
    prepare();
    int cut=(p-h)/2;
    List l(cut,a,0,true),r(p-h-cut,h-1-a,cut+a,false);
    if(start<0 || end<=start || end>int(l.mask.size()))return 3;
    int width=int(r.mask.size());
    Wide total=0,zero=0;
    for(int i=start;i<end;i++)zero+=l.mask[i]&1;
    for(int j=0;j<width;j+=96) {
        int last=std::min(j+96,width);
        for(int i=start;i<end;i++) {
            const auto& x=l.sums[i];
            for(int t=j;t<last;t++) {
                ++total;
                if(may_pass(x,r.sums[t]))check(l.mask[i]|r.mask[t]);
            }
        }
    }
    std::cout<<"complete "<<p<<" "<<a<<" "<<start<<" "<<end<<" "
             <<l.mask.size()<<" "<<width<<" "<<total<<" "<<zero*width<<" "
             <<broad<<" "<<inclusions<<" "<<substitutions<<"\n";
}
