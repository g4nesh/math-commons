// Reflected colors under a binary quotient, period 59.
// Inventory by antipodal subsets. Solve the physical constraints by binary elimination.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Mask = std::uint64_t;
constexpr int p = 59;
constexpr Mask bit(int j) { return Mask{1} << j; }
constexpr Mask full = bit(p)-1;
int weight(Mask m) { return __builtin_popcountll(m); }
int first(Mask m) { return __builtin_ctzll(m); }
void check(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
Mask rotate(Mask m,int j) { return ((m << j)&full) | (m >> (p-j)); }
Mask reverse(Mask m) {
    Mask a=0;
    for (;m;m&=m-1) a |= bit((p-first(m))%p);
    return a;
}

int moment(Mask m) {
    // 19^(-1) = 28 mod 59.
    int s=0,t=0;
    for (;m;m&=m-1) {
        int j=first(m);
        s+=j;
        t+=j*j;
    }
    return ((t-28*(s%p)*(s%p))%p+p)%p;
}
int target(Mask a,Mask b) { return (2*p-moment(a)-moment(b))%p; }

struct Lift { Mask f=0,g=0; };
struct Constraint { Mask syndrome=0,f=0; };
struct Lag { Mask da,db,am,ap,bm,bp; };

struct Search {
    std::array<Mask,p> u{};
    std::array<bool,p> square{};
    int k,other;
    explicit Search(Mask support,int n):k(n),other(39-n) {
        check((k==19 || k==20) && !(support&~full) && weight(support)==13,"parameters");
        for (int j=0;j<p;++j) {
            square[j*j%p]=true;
            u[j]=rotate(support,j);
            check(weight(support&u[j])%2==(j==0),"nonunit");
        }
    }
    Mask image(Mask f) const {
        Mask g=0;
        for (;f;f&=f-1) g ^= u[first(f)];
        return g;
    }
    void list() const {
        int raw=0,correct=0,admitted=0;
        for (Mask s=bit(k/2)-1;s<bit(29);) {
            ++raw;
            Mask a=k%2, b=a ? u[0] : 0;
            for (Mask m=s;m;m&=m-1) {
                int j=first(m)+1;
                a |= bit(j)|bit(p-j);
                b ^= u[j]^u[p-j];
            }
            if (weight(b)==k) {
                ++correct;
                int t=(k==19) ? target(a,b) : -1;
                if (t<0 || square[t]) {
                    ++admitted;
                    std::cout<<a<<' '<<b<<' '<<t<<'\n';
                }
            }
            Mask low=s&-s, next=s+low;
            s=next|(((s^next)/low)>>2);
        }
        std::cout<<"inventory "<<raw<<' '<<correct<<' '<<admitted<<'\n';
    }

    // Restrict G=U F to vanish on B, and fix the parity of F. When A
    // is deficient, exchange the two majority colors to fix one F bit.
    bool system(Mask a,Mask b,Lift& base,std::vector<Lift>& basis) const {
        std::array<Constraint,p+1> pivots{};
        Mask sites=full^a;
        if (k==19) sites &= sites-1;
        for (;sites;sites&=sites-1) {
            int j=first(sites);
            Mask f=bit(j), v=(u[j]&b)|bit(p);
            while (v) {
                auto& col=pivots[first(v)];
                if (!col.syndrome) {
                    col={v,f};
                    break;
                }
                v ^= col.syndrome;
                f ^= col.f;
            }
            if (!v) {
                Mask g=image(f);
                check(!(f&a) && !(g&b) && !(weight(f)%2),"kernel");
                basis.push_back({f,g});
            }
        }
        if (other%2) {
            if (!pivots[p].syndrome) return false;
            base.f=pivots[p].f;
            base.g=image(base.f);
            check(!(base.f&a) && !(base.g&b) && weight(base.f)%2,"offset");
        }
        return true;
    }

    static bool lag(const Lag& l,Mask f,Mask g,int d) {
        // Difference from the translated row is marked in A or F or both.
        if (weight(l.da | (f^rotate(f,d))) + weight(l.db | (g^rotate(g,d))) != 80)
            return false;
        return weight(f&l.ap)+weight(g&l.bp) == weight(f&l.am)+weight(g&l.bm);
    }
    static void literal(Mask a,Mask b,Mask f,Mask g) {
        std::array<int,p> x{},y{};
        for (int i=0;i<p;++i) {
            x[i]=(a&bit(i)) ? 0 : (f&bit(i)) ? 1 : 2;
            y[i]=(b&bit(i)) ? 0 : (g&bit(i)) ? 1 : 2;
        }
        for (int d=1;d<p;++d) {
            std::array<int,3> counts{};
            for (int i=0;i<p;++i) {
                ++counts[(3+x[(i+d)%p]-x[i])%3];
                ++counts[(3+y[(i+d)%p]-y[i])%3];
            }
            check(counts==std::array<int,3>{38,40,40},"failed literal witness");
        }
    }
    bool solve(Mask a) const {
        Mask b=image(a);
        check(!(a&~full) && weight(a)==k && reverse(a)==a && weight(b)==k,"invalid mask");
        check(k==20 || square[target(a,b)],"moment");
        std::array<Lag,30> lags;
        for (int j=1;j<=29;++j)
            lags[j]={a^rotate(a,j),b^rotate(b,j),rotate(a,p-j),rotate(a,j),rotate(b,p-j),rotate(b,j)};
        std::vector<Lift> basis;
        Lift current;
        bool possible=system(a,b,current,basis);
        std::array<Mask,32> counts{};
        counts[0]=possible ? bit(int(basis.size())) : 0;
        for (Mask i=0;i<counts[0];++i) {
            if (i) {
                const auto& t=basis[first(i)];
                current.f ^= t.f;
                current.g ^= t.g;
            }
            Mask f=current.f,g=current.g;
            if (weight(f)!=other) continue;
            ++counts[1];
            if (weight(g)!=other) continue;
            ++counts[2];
            int j=1;
            for (;j<=29 && lag(lags[j],f,g,j);++j) ++counts[2+j];
            if (j==30) {
                literal(a,b,f,g);
                std::cout<<"pair "<<a<<' '<<b<<' '<<f<<' '<<g<<'\n'<<std::flush;
                return true;
            }
        }
        std::cout<<"case "<<a<<' '<<b<<' '<<basis.size();
        for (Mask n:counts) std::cout<<' '<<n;
        std::cout<<'\n';
        return false;
    }
};
}

int main(int argc,char** argv) {
    try {
        check(argc==4,"usage: list|solve SUPPORT 19|20");
        Search worker(std::stoull(argv[2]),std::stoi(argv[3]));
        std::string command=argv[1];
        if (command=="list") worker.list();
        else if (command=="solve") {
            Mask a;
            while (std::cin>>a) {
                check(a && !(a&~full),"mask bounds");
                if (worker.solve(a)) return 0;
            }
            check(std::cin.eof(),"input");
        } else throw std::runtime_error("command");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
