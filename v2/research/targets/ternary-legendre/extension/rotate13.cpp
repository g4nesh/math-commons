// Compare X with omega V X. The sparse sum determines X at every site.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using W = std::uint64_t;
W bit(int i) {return W(1)<<i;}
int first(W x) {return __builtin_ctzll(x);}
int weight(W x) {return __builtin_popcountll(x);}
void need(bool flag,const char* message) {if (!flag) throw std::runtime_error(message);}

struct Term {
    // Two binary coefficients for the sum Z and two for X.
    W z0,z1,x0,x1;
    Term operator+(Term b) const {return {z0^b.z0,z1^b.z1,x0^b.x0,x1^b.x1};}
};

struct Partial {
    std::array<std::array<Term,24>,4> items;
    std::array<int,4> size{};
    void put(int code,Term item) {
        need(size[code]<24,"partial list");
        items[code][size[code]++]=item;
    }
};

struct Search {
    int p,h,d;
    W v,all,r0,r1;
    std::array<std::array<Term,4>,59> columns{};
    std::array<int,7> sites{};
    W sets=0,tested=0,nonzero=0,both=0,balanced=0,skew=0,pairs=0;
    W rot(W x,int i) const {return (x<<i&all)|(x>>(p-i));}
    W product(W x,W y) const {
        W z=0;
        for (;x;x &= x-1) z ^= rot(y,first(x));
        return z;
    }
    Search(int n,W mask,int distance):p(n),h((n+1)/3),d(distance),v(mask) {
        need((p==5 || p==11 || p==53 || p==59) && d>=2 && d<p && d<=7,"parameters");
        all=bit(p)-1;
        need(0<v && v<=all && (p<=11 || weight(v)==13),"multiplier");
        for (int j=0;j<p;++j) need(weight(v&rot(v,j))%2==(j==0),"unitarity");
        W poly=1^v^product(v,v),power=poly,inverse=1;
        for (int j=0;j<p-2;++j) {
            power=product(power,power);
            inverse=product(inverse,power);
        }
        need(product(poly,inverse)==1,"singular rotation");
        r1=product(v,inverse);
        r0=inverse^r1;
        need((r0^product(v,r1))==1 && (r1^product(v,r0^r1))==0,"inverse");
        for (int i=0;i<p;++i) {
            W a=rot(r0,i),b=rot(r1,i);
            columns[i][1]={bit(i),0,a,b};
            columns[i][2]={0,bit(i),b,a^b};
            columns[i][3]={bit(i),bit(i),a^b,a};
        }
    }
    void validate(Term q) {
        ++nonzero;
        W b0=q.z0^q.x0,b1=q.z1^q.x1;
        if ((b0|b1)!=all) return;
        ++both;
        if (weight(q.x1)!=2*h || weight(q.x0)!=2*h-1 ||
            weight(b0)!=2*h || weight(b1)!=2*h-1) return;
        ++balanced;
        need(product(v,q.x1)==b0 && product(v,q.x0^q.x1)==b1,"image");
        std::cout<<"word "<<q.z0<<' '<<q.z1<<' '<<q.x0<<' '<<q.x1<<'\n';
        W a=all^q.x1,f=all^q.x0,b=all^b1,g=all^b0;
        for (int j=1;j<=p/2;++j)
            if (weight(rot(a,j)&f)+weight(rot(b,j)&g)!=weight(rot(f,j)&a)+weight(rot(g,j)&b))
                return;
        ++skew;
        for (int j=1;j<=p/2;++j) {
            int sum=0;
            for (W c:{a,f,q.x0&q.x1,b,g,b0&b1}) sum+=weight(rot(c,j)&c);
            if (sum!=2*h-2) return;
        }
        ++pairs;
        std::cout<<"pair "<<q.z0<<' '<<q.z1<<' '<<q.x0<<' '<<q.x1<<'\n'<<std::flush;
        if (p>11) throw std::runtime_error("witness, pause");
    }
    template<int N> void build(Partial& out,int i,int tag,Term x) const {
        if constexpr (N==0) out.put(tag,x);
        else for (int c=1;c<=3;++c)
            build<N-1>(out,i+1,tag^c,x+columns[sites[i]][c]);
    }
    template<int D> void labels() {
        ++sets;
        Partial left,right;
        build<D/2>(left,0,0,{});
        build<D-D/2>(right,D/2,0,{});
        for (int i=0;i<4;++i) {
            int j=i^3;
            tested+=left.size[i]*right.size[j];
            for (int s=0;s<left.size[i];++s) {
                auto x=left.items[i][s];
                for (int t=0;t<right.size[j];++t) {
                    auto y=right.items[j][t];
                    if (((x.x0^y.x0)|(x.x1^y.x1))==all) validate(x+y);
                }
            }
        }
    }
    template<int D,int N> void support(int pos,int sum) {
        if constexpr (N==1) {
            int last=(p-sum%p)%p;
            if (last>=pos) {
                sites[D-1]=last;
                labels<D>();
            }
        } else {
            for (int j=pos;j<=p-N;++j) {
                sites[D-N]=j;
                support<D,N-1>(j+1,sum+j);
            }
        }
    }
    void run() {
        switch (d) {
            case 2: support<2,2>(0,0); break;
            case 3: support<3,3>(0,0); break;
            case 4: support<4,4>(0,0); break;
            case 5: support<5,5>(0,0); break;
            case 6: support<6,6>(0,0); break;
            case 7: support<7,7>(0,0); break;
        }
        std::cout<<"done "<<p<<' '<<v<<' '<<d<<' '<<r0<<' '<<r1;
        for (W n:{sets,tested,nonzero,both,balanced,skew,pairs}) std::cout<<' '<<n;
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD MASK DISTANCE");
        Search(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3])).run();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
