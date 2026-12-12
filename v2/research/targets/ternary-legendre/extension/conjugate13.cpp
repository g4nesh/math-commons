// Physical completions of a conjugate-reversal difference pattern.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using W = std::uint64_t;
using Row = std::array<W,60>;
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
int high(W x) {return 63-__builtin_clzll(x);}
W bit(int i) {return W(1)<<i;}
void need(bool ok,const char* reason) {if (!ok) throw std::runtime_error(reason);}

struct Ring {
    int p,h,mode;
    W all;
    Row k{};
    W rot(W x,int i) const {return (x<<i&all)|(x>>(p-i));}
    W apply(W x) const {
        W y=0;
        for (;x;x &= x-1) y ^= k[low(x)];
        return y;
    }
    Ring(int n,W u,int order):p(n),h((p+1)/3),mode(order) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need((mode==0 || mode==1) && u>0 && u<=all,"parameters");
        for (int i=0;i<p;++i) {
            W v=rot(u,i);
            need(wt(u&v)%2==(i==0),"unitarity");
            k[i]=bit(i);
            for (;v;v &= v-1) k[i] ^= bit((p-low(v))%p);
        }
    }
};

struct System {
    Row pivot,pre,kernel;
    int n;
    template<bool rev> static int index(W x) {return rev?high(x):low(x);}
    template<bool rev> void build(const Ring& r,W sites) {
        n=0;
        pivot.fill(0);
        while (sites) {
            int i=index<rev>(sites);
            W x=bit(i),y=r.k[i];
            sites ^= x;
            while (y) {
                int j=index<rev>(y);
                if (!pivot[j]) {
                    pivot[j]=y;
                    pre[j]=x;
                    break;
                }
                y ^= pivot[j];
                x ^= pre[j];
            }
            if (!y) kernel[n++]=x;
        }
    }
    template<bool rev> bool solve(W y,W& x) const {
        x=0;
        while (y) {
            int j=index<rev>(y);
            if (!pivot[j]) return false;
            y ^= pivot[j];
            x ^= pre[j];
        }
        return true;
    }
};

struct Test {
    const Ring& r;
    W H,T,S,common;
    int size;
    Row counts{};
    Test(const Ring& ring,W h,W t):r(ring),H(h),T(t),S(h^t),common(r.all^(h|t)) {
        need(H && (H|T)<=r.all && wt(H)%2==0 && r.apply(T)==H && !r.apply(H),"pattern");
        if (r.mode) {W u=T;T=S;S=u;}
        size=r.h-1+wt(T)%2;
    }
    // First traversal counts all disagreements and a signed transition.
    bool lag(W e,W f,W a,W b,int j) const {
        return wt((e^r.rot(e,j))|(f^r.rot(f,j)))+wt((a^r.rot(a,j))|(b^r.rot(b,j)))==4*r.h &&
               wt(r.rot(e,j)&f)+wt(r.rot(a,j)&b)==wt(r.rot(f,j)&e)+wt(r.rot(b,j)&a);
    }
    // The second uses the six individual masks and their directed counts.
    bool direct(W e,W f,W a,W b,int j) const {
        auto hits=[&](W x,W y){return wt(r.rot(x,j)&y);};
        W g=r.all^e^f,c=r.all^a^b;
        return hits(e,e)+hits(f,f)+hits(g,g)+hits(a,a)+hits(b,b)+hits(c,c)==2*r.h-2 &&
               hits(e,f)+hits(f,g)+hits(g,e)+hits(a,b)+hits(b,c)+hits(c,a)==2*r.h;
    }
    void witness(W e,W f) const {
        W a=e^H,b=f^T;
        need(!(e&f || a&b) && (r.apply(e)^e)==a &&
             (r.apply(f)^f)==(r.all^a^b),"witness masks");
        for (int j=1;j<r.p;++j) need(direct(e,f,a,b,j),"witness lag");
        std::cout<<"pair "<<H<<' '<<T<<' '<<e<<' '<<f<<'\n'<<std::flush;
        if (r.p>11) throw std::runtime_error("physical pair, pause");
    }
    template<bool rev> void complete(W e,W marked,W offset) {
        System sys;
        sys.build<rev>(r,r.all^(H|e));
        W f;
        if (!sys.solve<rev>(offset^e,f)) return;
        ++counts[4];
        f ^= marked;
        W a=e^H;
        counts[5]+=bit(sys.n);
        for (W i=0;i<bit(sys.n);++i) {
            if (i) f ^= sys.kernel[low(i)];
            W b=f^T;
            int w=wt(f);
            if (w<r.h-1 || w>r.h || wt(b)<r.h-1 || wt(b)>r.h || w+wt(b)!=r.p-size) continue;
            ++counts[6];
            int k=1;
            for (;k<=r.p/2;++k) {
                if (rev?!direct(e,f,a,b,r.p/2+1-k):!lag(e,f,a,b,k)) break;
                ++counts[6+k];
            }
            if (k>r.p/2) witness(e,f);
        }
    }
    template<bool rev> void run() {
        System sys;
        sys.build<rev>(r,common);
        for (W o=H;o;o=(o-1)&H) {
            if (2*wt(o)!=wt(H) || bool(o&(H&-H))==rev) continue;
            ++counts[0];
            W e;
            if (!sys.solve<rev>(H^r.apply(o),e)) continue;
            ++counts[1];
            W marked=H&T&~o;
            W offset=r.all^S^r.apply(marked);
            e ^= o;
            counts[2]+=bit(sys.n);
            for (W j=0;j<bit(sys.n);++j) {
                if (j) e ^= sys.kernel[low(j)];
                if (wt(e)!=size) continue;
                ++counts[3];
                complete<rev>(e,marked,offset);
            }
        }
        std::cout<<"done "<<H<<' '<<T<<' '<<sys.n;
        for (int i=0;i<=6+r.p/2;++i) std::cout<<' '<<counts[i];
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD MASK MODE < PATTERNS");
        Ring r(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3]));
        W h,t;
        while (std::cin>>h) {
            need(bool(std::cin>>t),"second mask");
            Test row(r,h,t);
            if (r.mode) row.run<true>(); else row.run<false>();
        }
        need(std::cin.eof(),"input");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
