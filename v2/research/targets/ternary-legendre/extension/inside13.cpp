// Affine equivalence of the two majority colors within one row.
// Enumerate independent sets on the cycles of multiplication by s.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __AVX512F__
#include <immintrin.h>
#endif

namespace {
using W=std::uint64_t;
W bit(int j) {return W(1)<<j;}
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
void need(bool test,const char* why) {if (!test) throw std::runtime_error(why);}

struct Bucket {
    std::vector<W> e,b,g;
    void put(W mask,W first,W second) {
        e.push_back(mask);
        b.push_back(first);
        g.push_back(second);
    }
};

struct Solver {
    int p,h,s,cut,edges=0;
    W u,all;
    std::array<W,60> neighbors{};
    std::array<int,60> ends{},order{};
    Bucket groups[2][21][4];
    W halves[2]{},joined=0,disjoint=0,balanced=0,skew=0,pairs=0;

    W rot(W x,int i) const {return ((x<<i)&all)|(x>>(p-i));}
    W dilate(W e) const {
        W f=0;
        for (;e;e&=e-1) f|=bit(low(e)*s%p);
        return f;
    }
    W image(W e) const {
        W b=0;
        for (;e;e&=e-1) b^=rot(u,low(e));
        return b;
    }

    Solver(int n,W operatorMask,int scale):p(n),h((n+1)/3),s(scale),cut(n/2),u(operatorMask) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(s>1 && s<p && u>0 && u<=all && (p<53 || wt(u)==13),"parameters");
        for (int j=0;j<p;++j) need(wt(u&rot(u,j))%2==(j==0),"operator");
        W seen=1,first=0;
        int k=0;
        for (int i=1;i<p;++i) {
            if (seen&bit(i)) continue;
            for (int j=i;!(seen&bit(j));j=j*s%p) {
                if (k<cut) first|=bit(j);
                order[k++]=j;
                seen|=bit(j);
                int next=j*s%p;
                neighbors[j]|=bit(next);
                neighbors[next]|=bit(j);
            }
        }
        need(seen==all && k==p-1 && wt(first)==cut,"cycle order");
        for (W m=first;m;m&=m-1) {
            int i=low(m);
            for (W a=neighbors[i]&~first;a;a&=a-1) {
                need(edges<2,"crossing edges");
                ends[i]|=1<<edges;
                ends[low(a)]|=1<<edges;
                ++edges;
            }
        }
    }

    void generate(int side,int pos,int end,int n,int tag,W e,W b,W g) {
        if (pos==end || n==h) {
            groups[side][n][tag].put(e,b,g);
            ++halves[side];
            return;
        }
        int i=order[pos];
        generate(side,pos+1,end,n,tag,e,b,g);
        if (!(e&neighbors[i]))
            generate(side,pos+1,end,n+1,tag|ends[i],e|bit(i),b^rot(u,i),g^rot(u,i*s%p));
    }

    void check(W e,W b,W g) {
        ++disjoint;
        if (wt(b)!=h || wt(g)!=h) return;
        W f=dilate(e);
        need(wt(e)==h && !(e&f || b&g) && image(e)==b && image(f)==g,"partitions");
        ++balanced;
        std::cout<<"word "<<e<<'\n';
        for (int j=1;j<=p/2;++j)
            if (wt(rot(e,j)&f)+wt(rot(b,j)&g)!=wt(rot(f,j)&e)+wt(rot(g,j)&b)) return;
        ++skew;
        for (int j=1;j<=p/2;++j) {
            int a=0;
            for (W c:{e,f,all^e^f,b,g,all^b^g}) a+=wt(rot(c,j)&c);
            if (a!=2*h-2) return;
        }
        ++pairs;
        std::cout<<"pair "<<e<<'\n'<<std::flush;
        if (p>11) throw std::runtime_error("physical pair, pause");
    }

    void join(const Bucket& a,const Bucket& b) {
        joined+=W(a.e.size())*b.e.size();
        // Tile the right lists so both image arrays stay in cache.
        for (std::size_t start=0;start<b.e.size();start+=1024) {
            std::size_t end=std::min(start+1024,b.e.size());
            for (std::size_t i=0;i<a.e.size();++i) {
                W x=a.b[i],y=a.g[i];
                std::size_t j=start;
#ifdef __AVX512F__
                auto vx=_mm512_set1_epi64(x),vy=_mm512_set1_epi64(y);
                for (;j+8<=end;j+=8) {
                    auto d=_mm512_xor_si512(vx,_mm512_loadu_si512(b.b.data()+j));
                    auto f=_mm512_xor_si512(vy,_mm512_loadu_si512(b.g.data()+j));
                    int mask=_mm512_testn_epi64_mask(d,f);
                    while (mask) {
                        std::size_t k=j+low(mask);
                        mask&=mask-1;
                        check(a.e[i]|b.e[k],x^b.b[k],y^b.g[k]);
                    }
                }
#endif
                for (;j<end;++j)
                    if (!((x^b.b[j])&(y^b.g[j]))) check(a.e[i]|b.e[j],x^b.b[j],y^b.g[j]);
            }
        }
    }

    void run() {
        generate(0,0,cut,0,0,0,0,0);
        generate(1,cut,p-1,0,0,0,0,0);
        for (int n=0;n<=h;++n)
            for (int a=0;a<(1<<edges);++a)
                for (int b=0;b<(1<<edges);++b)
                    if (!(a&b)) join(groups[0][n][a],groups[1][h-n][b]);
        std::cout<<"done "<<p<<' '<<u<<' '<<s<<' '<<edges;
        for (W x:{halves[0],halves[1],joined,disjoint,balanced,skew,pairs}) std::cout<<' '<<x;
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD OPERATOR MULTIPLIER");
        Solver(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3])).run();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
