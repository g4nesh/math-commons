// Affine correspondences between different majority letters at binary quotient weight 13.
// Reindex the second row by s and let L=D_s U. A single set E specifies
// both: (E,D) in X and (T,E) in the reindexed mate, D=L^-1 E and T=L E.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef __AVX512F__
#include <immintrin.h>
#endif

namespace {
using W=std::uint64_t;
W bit(int i) {return W(1)<<i;}
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
void need(bool good,const char* s) { if (!good) throw std::runtime_error(s); }
struct Triple {
    W e,d,t;
    int kind(W b) const {return int(bool(d&b))+2*int(bool(t&b));}
    Triple operator^(const Triple& y) const {return {e^y.e,d^y.d,t^y.t};}
};
struct Var {Triple v; W site;};
struct Space {Triple seed; std::array<Var,59> basis;};
struct Counts {
    W nodes=0,leaves=0,visits=0,disjoint=0,sized=0,accepted=0,skew=0,pairs=0;
};

struct Solver {
    int p,h,s,limit;
    W all,u,inv=0,focus;
    int target;
    std::array<Space,60> levels;
    Counts counts{};
    Solver(int n,W unit,int scale,int cutoff):p(n),h((n+1)/3),s(scale),limit(cutoff),u(unit) {
        need(p==5 || p==11 || p==53 || p==59,"unsupported period");
        all=bit(p)-1;
        need(0<u && u<=all && 0<s && s<p && limit>=1 && limit<=16,"parameters");
        for (W x=u;x;x&=x-1) inv |= bit((p-low(x))%p);
        need(image(inv,u)==1 && (p<53 || wt(u)==13),"unit");
    }
    W rot(W a,int j) const {return ((a<<j)&all)|(a>>(p-j));}
    W image(W a,W v) const {
        W t=0;
        for (;a;a&=a-1) t^=rot(v,low(a));
        return t;
    }
    W dilate(W a) const {
        W t=0;
        for (;a;a&=a-1) t|=bit(low(a)*s%p);
        return t;
    }
    void accept(Triple x) {
        auto [e,d,t]=x;
        ++counts.disjoint;
        if (wt(e)!=h || wt(d)!=h || wt(t)!=h) return;
        ++counts.sized;
        if (wt(e&focus)<target) return;
        ++counts.accepted;
        W b=image(e,u),g=image(d,u);
        need(!(e&(d|t)) && !(b&g) && dilate(b)==t && dilate(g)==e,"assignment");
        std::cout<<"word "<<e<<' '<<d<<' '<<t<<'\n';
        for (int j=1;j<=p/2;++j)
            if (wt(rot(e,j)&d)+wt(rot(b,j)&g)!=wt(rot(d,j)&e)+wt(rot(g,j)&b)) return;
        ++counts.skew;
        for (int j=1;j<=p/2;++j) {
            int a=0;
            for (W c:{e,d,all^e^d,b,g,all^b^g}) a+=wt(c&rot(c,j));
            if (a!=2*h-2) return;
        }
        ++counts.pairs;
        std::cout<<"pair "<<e<<' '<<d<<' '<<t<<'\n'<<std::flush;
        if (p>11) throw std::runtime_error("witness requires review");
    }

    void finish(const Space& z,int n) {
        ++counts.leaves;
        counts.visits+=bit(n);
        Triple x=z.seed;
#ifdef __AVX512F__
        if (n>=3) {
            // Eight consecutive assignments in the scalar Gray traversal.
            alignas(64) W a[8],b[8],c[8];
            Triple y{};
            for (int i=0;i<8;++i) {
                if (i) y=y^z.basis[low(i)].v;
                a[i]=y.e; b[i]=y.d; c[i]=y.t;
            }
            const auto va=_mm512_load_si512(a);
            const auto vb=_mm512_load_si512(b);
            const auto vc=_mm512_load_si512(c);
            for (int i=0;i<(1<<(n-3));++i) {
                if (i) x=x^z.basis[3+low(i)].v;
                auto e=_mm512_xor_si512(va,_mm512_set1_epi64(x.e));
                auto d=_mm512_xor_si512(vb,_mm512_set1_epi64(x.d));
                auto t=_mm512_xor_si512(vc,_mm512_set1_epi64(x.t));
                int mask=_mm512_testn_epi64_mask(e,_mm512_or_si512(d,t));
                // Reverse the lane order on odd blocks to match scalar Gray order.
                while (mask) {
                    int k=(i&1)?31-__builtin_clz(unsigned(mask)):low(mask);
                    mask^=1<<k;
                    accept(x^Triple{a[k],b[k],c[k]});
                }
            }
            return;
        }
#endif
        for (int i=0;i<(1<<n);++i) {
            if (i) x=x^z.basis[low(i)].v;
            if (!(x.e&(x.d|x.t))) accept(x);
        }
    }

    // Keep the final basis coordinates in the chosen half as long as possible.
    // Each variable owns a site of E on which only that basis vector is 1.
    void visit(int level,int n,int left,int selected,int rejected) {
        if (left<target || selected>h || rejected>p-h) return;
        ++counts.nodes;
        const Space& z=levels[level];
        if (n<=limit) {
            finish(z,n);
            return;
        }
        const Var& last=z.basis[n-1];
        W site=last.site;
        visit(level,n-1,left-int(bool(site&focus)),selected,rejected+1);
        if (selected==h) return;

        // Setting the free bit of E to one also requires D_i=T_i=0.
        // Project the remaining basis to those two bits and solve both at once.
        Triple seed=z.seed^last.v;
        int j=0,k=n-1;
        while (j<n-1 && !((z.basis[j].v.d|z.basis[j].v.t)&site)) ++j;
        Triple pre[4]{};
        if (j<n-1) {
            int f=z.basis[j].v.kind(site);
            pre[f]=z.basis[j].v;
            for (k=j+1;k<n-1;++k) {
                int g=z.basis[k].v.kind(site);
                if (g && f!=g) {
                    pre[g]=z.basis[k].v;
                    pre[f^g]=pre[f]^pre[g];
                    break;
                }
            }
        }
        int c=seed.kind(site);
        if (c && !pre[c].e) return;
        auto& child=levels[level+1];
        child.seed=seed^pre[c];
        int m=0;
        for (int i=0;i<n-1;++i) {
            if (i==j || i==k) continue;
            const Var& b=z.basis[i];
            child.basis[m++]={b.v^pre[b.v.kind(site)],b.site};
        }
        visit(level+1,m,left,selected+1,rejected);
    }

    void run(int part) {
        focus=bit(p/2)-1;
        target=h/2;
        if (part) {
            focus^=all;
            target=h-target+1;
        }
        counts={};
        int r=1;
        while ((r*s)%p!=1) ++r;
        auto& root=levels[0];
        root.seed={};
        int n=0;
        int anchor=low(all^focus);
        for (W region:{all^focus,focus}) {
            for (W a=region&~bit(anchor);a;a&=a-1) {
                int i=low(a);
                W e=bit(i)|bit(anchor);
                W d=rot(inv,(r*i)%p)^rot(inv,(r*anchor)%p);
                root.basis[n++]={{e,d,dilate(image(e,u))},bit(i)};
            }
        }
        need(n==p-1,"parity basis");
        visit(0,n,wt(focus),0,0);
        auto c=counts;
        std::cout<<"done "<<p<<' '<<u<<' '<<s<<' '<<limit<<' '<<part;
        for (W v:{c.nodes,c.leaves,c.visits,c.disjoint,c.sized,c.accepted,c.skew,c.pairs})
            std::cout<<' '<<v;
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc==5,"usage: PERIOD UNIT SCALE CUTOFF");
        Solver a(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]));
        a.run(0);
        a.run(1);
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
