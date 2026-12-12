// Fixed masks at a reflected common color for the quadratic-residue quotient.
// A necklace on the nonsquares parametrizes an orbit of even kernel words.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Word = std::uint64_t;
Word bit(int j) {return Word(1)<<j;}
int first(Word m) {return __builtin_ctzll(m);}
int size(Word m) {return __builtin_popcountll(m);}
void need(bool ok,const char* msg) {if (!ok) throw std::runtime_error(msg);}

struct Enumeration {
    int p,m,h;
    Word all, u=0, count=0;
    std::array<Word,59> k{};
    std::array<Word,29> basis{};
    std::array<int,30> word{};
    std::array<Word,60> dist{};

    explicit Enumeration(int period):p(period),m(p/2),h((p+1)/3) {
        need(p==11 || p==59, "period");
        all = bit(p)-1;
        for (int j=1;j<p;++j) u |= bit((j*j)%p);
        for (int i=0;i<p;++i) {
            k[i] = bit(i);
            for (Word v=u;v;v &= v-1) k[i] ^= bit((2*p-i-first(v))%p);
        }
        Word seen = 0;
        std::array<Word,59> pivots{};
        int t = 2;
        for (int j=0;j<m;++j) {
            seen |= bit(t);
            Word x = basis[j] = k[t];
            Word y = 0;
            for (Word v=x;v;v &= v-1) y ^= k[first(v)];
            need(!y && size(x)%2==0, "nonfixed column");
            while (x && pivots[first(x)]) x ^= pivots[first(x)];
            need(x, "dependent orbit");
            pivots[first(x)] = x;
            t = (4*t)%p;
        }
        need(t==2 && seen==(all^u^1), "nonsquare orbit");
    }
    void generate(int j,int period,Word seed,Word v) {
        if (j>m) {
            if (m%period) return;
            ++count;
            int w=size(v);
            dist[w]+=period;
            dist[p-w]+=period;
            if (w==h || p-w==h-1) {
                need(period==m,"stabilizer");
                std::cout<<"color "<<seed<<' '<<(w==h?v:all^v)<<'\n';
            }
            return;
        }
        int x=word[j-period];
        word[j]=x;
        generate(j+1,period,(seed<<1)|x,v^(x?basis[j-1]:0));
        if (!x) {
            word[j]=1;
            generate(j+1,j,(seed<<1)|1,v^basis[j-1]);
        }
    }
    void run() {
        generate(1,1,0,0);
        need(count==2+(bit(m)-2)/m, "necklace total");
        // Cross-check every weight without orbit reduction. Select columns
        // independently from all coordinates in increasing order.
        std::array<Word,59> pivots{};
        std::array<Word,60> weights{};
        std::array<Word,29> vectors{};
        int n=0;
        for (int j=0;j<p;++j) {
            Word x=k[j];
            while (x && pivots[first(x)]) x ^= pivots[first(x)];
            if (x) {
                need(n<m,"high rank");
                pivots[first(x)]=x;
                vectors[n++]=x;
            }
        }
        need(n==m,"low rank");
        Word v=0;
        for (Word j=0;j<bit(m);++j) {
            if (j) v ^= vectors[first(j)];
            int w=size(v);
            ++weights[w];
            ++weights[p-w];
        }
        need(weights==dist,"orbit distribution");
        std::cout<<"inventory "<<p<<' '<<u<<' '<<count;
        for (int j=0;j<=p;++j) std::cout<<' '<<dist[j];
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==2,"usage: PERIOD");
        Enumeration(std::stoi(argv[1])).run();
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
