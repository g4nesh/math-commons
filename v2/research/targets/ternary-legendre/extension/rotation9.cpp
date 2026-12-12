// Nonidentity rotation, eight or nine changes. Screen labels in parallel
// by the trace equation at each changed position.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef __BMI2__
#include <immintrin.h>
#endif

namespace {
using W = std::uint64_t;
W bit(int i) {return W(1)<<i;}
int first(W x) {return __builtin_ctzll(x);}
int weight(W x) {return __builtin_popcountll(x);}
void need(bool flag,const char* message) {if (!flag) throw std::runtime_error(message);}
unsigned gather(W row,W sites) {
#ifdef __BMI2__
    return _pext_u64(row,sites);
#else
    unsigned r=0;
    for (int j=0;sites;++j,sites&=sites-1) r|=((row>>first(sites))&1)<<j;
    return r;
#endif
}

struct Letter {
    W a,b;
    Letter operator+(Letter x) const {return {a^x.a,b^x.b};}
};

template<int D> struct Search {
    static_assert(D==8 || D==9);
    static constexpr int L=(D==8 ? 1640 : 4921), N=8*((L+511)/512), B=D-7;
    using Labels=std::array<unsigned char,D>;
    using Mask=std::array<W,N>;
    std::array<Labels,L> labels{};
    int filled=0;
    struct alignas(64) Row {
        std::array<Mask,64> low{},middle{};
        std::array<Mask,1<<(2*B)> high{};
    };
    std::array<Row,D-1> table{};
    int p,h;
    W v,all;
    Letter inv{};
    std::array<std::array<Letter,4>,59> columns{};
    std::array<Letter,59> rows{};
    std::array<int,D> site{};
    W reps=0,sym=0,traces=0,both=0,balanced=0,skew=0,pairs=0;
    W rot(W x,int i) const {return (x<<i&all)|(x>>(p-i));}
    W star(W x) const {
        W y=x&1;
        for (x&=~W(1);x;x&=x-1) y|=bit(p-first(x));
        return y;
    }
    W product(W x,W y) const {
        W z=0;
        for (;x;x&=x-1) z^=rot(y,first(x));
        return z;
    }
    void generate(Labels& a,int pos,int sum) {
        if (pos==D) {
            if (sum==3) {
                need(filled<L,"too many labels");
                labels[filled++]=a;
            }
            return;
        }
        for (int j=1;j<=3;++j) {
            a[pos]=j;
            generate(a,pos+1,sum^j);
        }
    }
    // For fixed endpoint i the other sites are in increasing order.
    // Split into 3, 3 and B. The first table records even parity and the
    // others odd parity. Their XOR marks exactly even total parity.
    template<int K,bool even> void half(int i,int start,std::array<Mask,1<<(2*K)>& part) {
        std::array<std::array<Mask,4>,K> edge{};
        for (int k=0;k<K;++k) {
            int j=start+k+(start+k>=i);
            for (int c=1;c<=3;++c) for (int t=0;t<L;++t) {
                int value=1+(c-1+labels[t][j]-1)%3;
                if (labels[t][i]!=value) edge[k][c][t/64]|=bit(t%64);
            }
        }
        if constexpr (even) for (int t=0;t<L;++t) part[0][t/64]|=bit(t%64);
        for (int q=1;q<(1<<(2*K));++q) {
            int k=first(q)%K;
            int c=((q>>k)&1)+2*((q>>(k+K))&1);
            int prev=q&~((1+(1<<K))<<k);
            for (int b=0;b<N;++b) part[q][b]=part[prev][b]^edge[k][c][b];
        }
    }
    Search(int n,W mask):p(n),h((n+1)/3),v(mask) {
        need(p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(0<v && v<=all && (p==11 || weight(v)==13),"multiplier");
        for (int j=0;j<p;++j) need(weight(v&rot(v,j))%2==(j==0),"unitarity");
        W poly=1^v^product(v,v),power=poly,inverse=1;
        for (int j=0;j<p-2;++j) {
            power=product(power,power);
            inverse=product(inverse,power);
        }
        need(product(poly,inverse)==1,"singular rotation");
        W b=product(v,inverse),a=inverse^b;
        inv={a,b};
        need((a^product(v,b))==1 && b==product(v,a^b),"inverse");
        need((a^star(a^b))==1 && b==star(b),"adjoint");
        for (int i=0;i<p;++i) {
            W x=rot(a,i),y=rot(b,i);
            columns[i][1]={x,y};
            columns[i][2]={y,x^y};
            columns[i][3]={x^y,x};
            rows[i]={rot(star(a),i),rot(star(b),i)};
        }
        Labels v0{};
        generate(v0,0,0);
        need(filled==L,"label count");
        for (int i=0;i<D-1;++i) {
            half<3,true>(i,0,table[i].low);
            half<3,false>(i,3,table[i].middle);
            half<B,false>(i,6,table[i].high);
        }
    }
    void emit(Letter z,Letter x) {
        ++balanced;
        Letter y=z+x;
        need(product(v,x.b)==y.a && product(v,x.a^x.b)==y.b,"image");
        auto show=[&](const char* tag) {
            std::cout<<tag<<' '<<z.a<<' '<<z.b<<' '<<x.a<<' '<<x.b<<'\n';
        };
        show("word");
        W a=all^x.b,f=all^x.a,b=all^y.b,g=all^y.a;
        for (int j=1;j<=p/2;++j)
            if (weight(rot(a,j)&f)+weight(rot(b,j)&g)!=weight(rot(f,j)&a)+weight(rot(g,j)&b))
                return;
        ++skew;
        for (int j=1;j<=p/2;++j) {
            int sum=0;
            for (W c:{a,f,x.a&x.b,b,g,y.a&y.b}) sum+=weight(rot(c,j)&c);
            if (sum!=2*h-2) return;
        }
        ++pairs;
        show("pair");
        std::cout.flush();
        if (p!=11) throw std::runtime_error("witness, pause");
    }
    void check(const Labels& a,Letter x,int copies) {
        Letter z{};
        for (int j=0;j<D;++j) {
            if (a[j]&1) z.a|=bit(site[j]);
            if (a[j]&2) z.b|=bit(site[j]);
        }
        Letter y=x+z;
        need((y.a|y.b)==all,"trace test");
        both+=copies;
        if (weight(x.b)!=2*h || weight(x.a)!=2*h-1 ||
            weight(y.a)!=2*h || weight(y.b)!=2*h-1) return;
        emit(z,x);
        if (copies==2) emit({star(z.b),star(z.a)},{star(y.b),star(y.a)});
    }
    void screen(W s,int copies) {
        ++reps;
        sym+=(copies==1);
        alignas(64) Mask keep{};
        for (int i=0;i<D-1;++i) {
            W others=s^bit(site[i]);
            auto r=rows[site[i]];
            unsigned x=gather(r.a,others),y=gather(r.b,others);
            const auto& lo=table[i].low[(x&7)+8*(y&7)];
            const auto& mid=table[i].middle[((x>>3)&7)+(y&56)];
            const auto& hi=table[i].high[(x>>6)+((y>>6)<<B)];
            for (int j=0;j<N;++j) {
                W pass=lo[j]^mid[j]^hi[j];
                keep[j]=i==0 ? pass : keep[j]&pass;
            }
        }
        for (int j=0;j<N;++j) {
            traces+=copies*weight(keep[j]);
            for (W left=keep[j];left;left&=left-1) {
                const auto& a=labels[64*j+first(left)];
                Letter x{};
                for (int k=0;k<D;++k) x=x+columns[site[k]][a[k]];
                if ((x.a|x.b)==all) check(a,x,copies);
            }
        }
    }
    template<int K> void support(int pos,int sum,W s,W rev) {
        if constexpr (K==1) {
            int last=(p-sum%p)%p;
            if (last<pos) return;
            site[D-1]=last;
            s|=bit(last);
            rev|=bit(p-last);
            if (s<=rev) screen(s,s==rev ? 1 : 2);
        } else {
            for (int j=pos;j<=p-K;++j) {
                site[D-K]=j;
                support<K-1>(j+1,sum+j,s|bit(j),rev|bit(j ? p-j : 0));
            }
        }
    }
    void run() {
        support<D>(0,0,0,0);
        W count=2*reps-sym;
        std::cout<<"done "<<p<<' '<<v<<' '<<D<<' '<<inv.a<<' '<<inv.b;
        for (W n:{count,count*L,reps,sym,traces,both,balanced,skew,pairs}) std::cout<<' '<<n;
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD MASK DISTANCE");
        int p=std::stoi(argv[1]),d=std::stoi(argv[3]);
        W v=std::stoull(argv[2]);
        if (d==9) Search<9>(p,v).run();
        else if (d==8) Search<8>(p,v).run();
        else throw std::runtime_error("distance");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
