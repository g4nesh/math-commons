// Two comparisons in which the second row has reversed skew.
// Mode R compares X with omega times the plain reversal of Y.
// Mode C compares X with the letterwise conjugate of a translate of Y.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using W = std::uint64_t;
W bit(int j) {return W(1)<<j;}
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
void need(bool v,const char* message) {if (!v) throw std::runtime_error(message);}
using Array = std::array<W,59>;
using Counts = std::array<W,8>;

struct Ring {
    int p,h;
    W u,all;
    Ring(int n,W mask):p(n),h((p+1)/3),u(mask) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(u && u<=all && (p<53 || wt(u)==13),"operator");
        for (int j=0;j<p;++j) need(wt(u&rotate(u,j))%2==(j==0),"unitarity");
    }
    W rotate(W x,int j) const {return (x<<j&all)|(x>>(p-j));}
    W image(W a,W v) const {
        W y=0;
        for (;a;a &= a-1) y ^= rotate(v,low(a));
        return y;
    }
    W star(W x) const {
        W y=0;
        for (;x;x &= x-1) y |= bit((p-low(x))%p);
        return y;
    }
    void check(W e,W f,W b,W g,Counts& ct,bool reverse,int d) const {
        need(!(e&f || b&g) && wt((e^b)|(f^g))==d,"distance");
        if (reverse) {
            need(star(image(e,u))==g && star(image(f,u))==(all^b^g),"rotation");
        } else {
            need(image(e,u)==b && image(f,u)==(all^b^g),"conjugation");
        }
        ++ct[5];
        std::cout<<"word "<<d<<' '<<e<<' '<<f<<' '<<b<<' '<<g<<'\n';
        for (int j=1;j<=p/2;++j)
            if (wt(rotate(e,j)&f)+wt(rotate(g,j)&b)!=wt(rotate(f,j)&e)+wt(rotate(b,j)&g))
                return;
        ++ct[6];
        for (int j=1;j<=p/2;++j) {
            int same=0;
            for (W x:{e,f,all^e^f,b,g,all^b^g}) same+=wt(rotate(x,j)&x);
            if (same!=2*h-2) return;
        }
        ++ct[7];
        std::cout<<"pair "<<d<<' '<<e<<' '<<f<<' '<<b<<' '<<g<<'\n'<<std::flush;
        if (p>11) throw std::runtime_error("physical witness, pause");
    }
    void summary(char mode,int d,const Counts& c) const {
        std::cout<<"done "<<mode<<' '<<p<<' '<<u<<' '<<d;
        for (W n:c) std::cout<<' '<<n;
        std::cout<<'\n';
    }
};

struct Reversed : Ring {
    Array col{};
    std::array<int,7> indices{};
    Counts cnt{};
    Reversed(int n,W mask):Ring(n,mask) {
        for (int i=0;i<p;++i) col[i]=star(rotate(u,i));
    }
    void label(int d,int i,int target,W a,W b,W c,W f) {
        // Z=a+omega b. Its image LZ has binary coefficients c,f.
        int from=i+1==d?target:1;
        int to=i+1==d?target:3;
        if (!from) return;
        int j=indices[i];
        for (int k=from;k<=to;++k) {
            W s=a|((k&1)?bit(j):0),t=b|((k&2)?bit(j):0);
            W v=c^((k&1)?col[j]:0),w=f^((k&2)?col[j]:0);
            if (i+1<d) {
                label(d,i+1,target^k,s,t,v,w);
                continue;
            }
            ++cnt[2];
            // X=omega^2 Z+LZ and P=X+Z.
            W x=v^s^t,y=w^s;
            if ((x|y)!=all) continue;
            ++cnt[3];
            W z=x^s,q=y^t;
            if ((z|q)!=all) continue;
            ++cnt[4];
            if (wt(y)!=2*h || wt(x)!=2*h-1 || wt(z)!=2*h || wt(q)!=2*h-1) continue;
            check(all^y,all^x,all^q,all^z,cnt,true,d);
        }
    }
    template<int D,int K> void support(int start,W covered) {
        if (wt(all^covered)>(D-K)*(wt(u)+1)) {
            // Track all skipped completions in the binomial support count.
            W n=1;
            for (int i=1;i<=D-K;++i) n=n*(p-start-i+1)/i;
            cnt[0]+=n;
            return;
        }
        for (int j=start;j<=p-D+K;++j) {
            W next=covered|bit(j)|col[j];
            indices[K]=j;
            if constexpr (K+1<D) support<D,K+1>(j+1,next);
            else {
                ++cnt[0];
                if (next!=all) continue;
                ++cnt[1];
                label(D,0,3,0,0,0,0);
            }
        }
    }
    template<int D> void solve() {
        if (D>p) return;
        cnt.fill(0);
        support<D,0>(0,0);
        summary('R',D,cnt);
        if constexpr (D<7) solve<D+1>();
    }
};

struct Conjugated : Ring {
    W m;
    int width;
    Array cols{};
    std::array<Counts,2> counts{};
    Conjugated(int n,W mask,W inverse,int w):Ring(n,mask),m(inverse),width(w) {
        need((w==2 || w==4 || w==6) && w<p,"difference size");
        need(m<=all && wt(m)%2==0 && (m^image(m,u))==(all^1),"inverse");
        for (int i=0;i<p;++i) cols[i]=rotate(m,i);
    }
    void complete(W e,W b,W delta) {
        W outside=all^(e|b);
        int size=2*h-1-wt(e);
        W seed=image(outside,m)^(size%2?all:0);
        struct Change {W pick,value;};
        std::array<Change,64> choices;
        choices[0]={0,0};
        int n=1;
        for (W s=delta;s;s &= s-1) {
            int j=low(s);
            for (int i=0;i<n;++i)
                choices[i+n]={choices[i].pick|bit(j),choices[i].value^cols[j]};
            n*=2;
        }
        auto visit=[&](W extra,W change,int r) {
            Counts& c=counts[r];
            W block=outside^extra;
            W origin=seed^change;
            c[2]+=n;
            for (int i=0;i<n;++i) {
                W d=block|choices[i].pick;
                if (wt(d)%2) continue;
                ++c[3];
                W f=origin^choices[i].value,g=f^d;
                if ((e&f) || (b&g)) continue;
                ++c[4];
                if (wt(f)==size && wt(g)==size) check(e,f,b,all^b^g,c,false,width+r);
            }
        };
        visit(0,0,0);
        for (W r=outside;r;r &= r-1) visit(bit(low(r)),cols[low(r)],1);
    }
    void visit(int start,int left,int sum,W d,W a) {
        if (left==1) {
            int j=(p-sum%p)%p;
            if (j<start) return;
            for (Counts& c:counts) ++c[0];
            W e=a^cols[j],delta=d|bit(j);
            if (wt(e)==p-h+1) e ^= all;
            else if (wt(e)!=h) return;
            W b=e^delta;
            if (wt(b)!=wt(e)) return;
            for (Counts& c:counts) ++c[1];
            complete(e,b,delta);
        } else {
            for (int i=start;i<=p-left;++i) visit(i+1,left-1,sum+i,d|bit(i),a^cols[i]);
        }
    }
    void solve() {
        visit(0,width,0,0,0);
        for (int r=0;r<2;++r) summary('C',width+r,counts[r]);
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==3 || argc==5,"usage: PERIOD OPERATOR [INVERSE WIDTH]");
        int n=std::stoi(argv[1]);
        W mask=std::stoull(argv[2]);
        if (argc==3) Reversed(n,mask).solve<1>();
        else Conjugated(n,mask,std::stoull(argv[3]),std::stoi(argv[4])).solve();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
