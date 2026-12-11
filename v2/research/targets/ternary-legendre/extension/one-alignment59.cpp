// Quotients with one monomial primitive component. V is the binary norm-one lift
// of the other component. Compare a cyclic group walk with a coset decomposition.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>

namespace {
using Mask = std::uint64_t;
void check(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }
Mask bit(int j) { return Mask{1} << j; }

struct Ring {
    int p;
    Mask all, squares=0, n;
    explicit Ring(int prime):p(prime) {
        check(p==11 || p==19 || p==59,"period");
        all=bit(p)-1;
        for (int i=1;i<p;++i) squares |= bit(i*i%p);
        n=bit((p-1)/2)+1;
        check(n%(3*p)==0 && std::gcd(n/p,Mask(p))==1,"subgroups");
    }
    Mask rotate(Mask v,int j) const { return ((v<<j)&all) | (v>>(p-j)); }
    Mask multiply(Mask a,Mask b) const {
        Mask c=0;
        for (;b;b&=b-1) c ^= rotate(a,__builtin_ctzll(b));
        return c;
    }
    Mask power(Mask a,Mask e) const {
        Mask b=1;
        for (;e;e>>=1) {
            if (e&1) b=multiply(b,a);
            a=multiply(a,a);
        }
        return b;
    }
    Mask generator() const {
        for (Mask a=1;a<all;a+=2) {
            if (__builtin_parityll(a)==0) continue;
            Mask g=power(a,n-2);
            if (power(g,n)!=1 || power(g,n/3)==1 || power(g,n/p)==1) continue;
            if (p==59 && power(g,n/3033169)==1) continue;
            return g;
        }
        throw std::runtime_error("generator");
    }
};

struct Table {
    std::array<std::array<Mask,256>,8> t{};
    Table(const Ring& r,Mask x) {
        for (int j=0;j<r.p;++j)
            for (int i=0;i<(1<<(j%8));++i)
                t[j/8][i+(1<<(j%8))] = t[j/8][i]^r.rotate(x,j);
    }
    Mask operator()(Mask y) const {
        Mask x=0;
        for (int j=0;j<8;++j) x ^= t[j][(y>>(8*j))&255];
        return x;
    }
};

struct Bin { Mask count=0, least=~Mask{0}; };
struct Census {
    Ring r;
    // phase, weight of U, change in weight on adding 1
    Bin bins[3][60][3]{};
    explicit Census(int p):r(p) {}

    void record(Mask v,int phase,Mask a,Mask b) {
        int w=__builtin_popcountll(a|b);
        int delta=(b&1) ? 0 : (a&1) ? -1 : 1;
        Bin& bin=bins[phase-1][w][delta+1];
        ++bin.count;
        bin.least=std::min(bin.least,v);
    }

    void walk() {
        Table next(r,r.generator()), times_s(r,r.squares);
        Mask v=1;
        for (Mask i=0;i<r.n;++i,v=next(v)) {
            if (i%(r.n/(3*r.p))==0) continue;
            // At principal phase 1, U = 1 + F(V+1), with F = 1+S+w(J+1).
            Mask a=v^times_s(v)^r.squares, b=v^1;
            record(v,1,a,b);
            record(v,2,a^r.all,b^r.all);
            record(v,3,a,b^r.all);
        }
        check(v==1,"cycle");
    }

    void cosets() {
        Mask step=r.power(r.generator(),r.p);
        Mask e0=r.all^r.squares, e1=r.all^1;
        Mask v=1, f0=1^r.squares, f1=r.all^1;
        for (Mask i=0;i<r.n/r.p;++i) {
            if (i%(r.n/(3*r.p))!=0) {
                for (int j=0;j<r.p;++j) {
                    // E + Z^j V F + phase J. Rotate both planes of V F.
                    Mask a=e0^r.rotate(f0,j), b=e1^r.rotate(f1,j);
                    for (int phase=1;phase<=3;++phase)
                        record(r.rotate(v,j),phase,a^((phase&1)?r.all:0),b^((phase&2)?r.all:0));
                }
            }
            v=r.multiply(v,step);
            f0=r.multiply(f0,step);
            f1=r.multiply(f1,step);
        }
        check(v==1 && f0==(1^r.squares) && f1==(r.all^1),"cosets");
    }

    void report() const {
        std::cout<<"p "<<r.p<<" components "<<r.n-3*r.p<<"\n";
        for (int v=1;v<=3;++v) {
            Mask total=0;
            for (int w=0;w<=r.p;++w)
                for (int d=-1;d<=1;++d) {
                    const Bin& bin=bins[v-1][w][d+1];
                    if (!bin.count) continue;
                    total+=bin.count;
                    std::cout<<v<<' '<<w<<' '<<w+d<<' '<<bin.count<<' '<<bin.least<<"\n";
                }
            check(total==r.n-3*r.p,"component coverage");
        }
    }
};
}

int main(int argc,char** argv) {
    try {
        check(argc==3,"usage: PERIOD walk|cosets");
        Census census(std::stoi(argv[1]));
        std::string mode=argv[2];
        if (mode=="walk") census.walk();
        else if (mode=="cosets") census.cosets();
        else throw std::runtime_error("traversal");
        census.report();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
