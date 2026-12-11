// Matching a whole color across a reflection: enumerate short common or switched blocks.
// All polynomials here are packed binary coefficient masks, except for explicit carries.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word=std::uint64_t;
using Columns=std::array<Word,59>;
Word bit(int i) {return Word{1}<<i;}
int first(Word m) {return __builtin_ctzll(m);}
int size(Word m) {return __builtin_popcountll(m);}
void need(bool ok,const char* why) {if(!ok) throw std::runtime_error(why);}

struct Linear {
    Columns basis{},source{};
    std::vector<Word> kernel;
    void add(Word x, Word y) {
        while (y) {
            int i=first(y);
            if (!basis[i]) {
                basis[i]=y; source[i]=x;
                return;
            }
            y^=basis[i]; x^=source[i];
        }
        kernel.push_back(x);
    }
    bool solve(Word y, Word& x) const {
        x=0;
        while (y) {
            int i=first(y);
            if (!basis[i]) return false;
            y^=basis[i]; x^=source[i];
        }
        return true;
    }
    template<class Fn> void visit(Word x,Fn fn) const {
        fn(x);
        for (Word i=1;i<bit(int(kernel.size()));++i) {
            x^=kernel[first(i)];
            fn(x);
        }
    }
};

struct Ring {
    int p,h;
    Word all,u;
    Columns k{};
    explicit Ring(int n, Word support):p(n),h((n+1)/3),u(support) {
        need(n==5 || n==11 || n==53 || n==59,"period");
        all=bit(p)-1;
        need(u<=all && multiply(u,star(u))==1,"unit");
        for (int i=0;i<p;++i) k[i]=bit(i)^star(rot(u,i));
        for (int i=0;i<p;++i) need(!apply(k[i]) && size(k[i])%2==0,"involution");
    }
    Word rot(Word m,int d) const {return ((m<<d)&all)|(m>>(p-d));}
    Word star(Word m) const {
        Word x=0;
        for (;m;m&=m-1) x^=bit((p-first(m))%p);
        return x;
    }
    Word multiply(Word a,Word b) const {
        Word m=0;
        for (;b;b&=b-1) m^=rot(a,first(b));
        return m;
    }
    Word apply(Word a) const {
        Word m=0;
        for (;a;a&=a-1) m^=k[first(a)];
        return m;
    }
    Linear restrict_to(Word m) const {
        Linear l;
        for (;m;m&=m-1) l.add(bit(first(m)),k[first(m)]);
        return l;
    }
    // Enumerate the even subcode using columns of K, and odd words by complementation.
    void inventory(int limit) const {
        need(limit>0 && limit<=p/2,"short block bound");
        Linear span;
        for (int j=0;j<p;++j) span.add(bit(j),k[j]);
        std::vector<Word> b,shorts;
        for (Word m:span.basis) if (m) b.push_back(m);
        need(int(b.size())==p/2 && int(span.kernel.size())==p/2+1,"rank");
        std::array<Word,60> distribution{};
        Word v=0;
        for (Word i=0;i<bit(p/2);++i) {
            if (i) v^=b[first(i)];
            int w=size(v);
            ++distribution[w]; ++distribution[p-w];
            if (w>0 && w<=limit) shorts.push_back(v);
            if (p-w<=limit) shorts.push_back(all^v);
        }
        std::cout<<"distribution "<<p<<' '<<u;
        for (int i=0;i<=p;++i) std::cout<<' '<<distribution[i];
        std::cout<<'\n';
        std::sort(shorts.begin(),shorts.end());
        for (Word t:shorts) {
            need(t && !apply(t),"fixed set");
            std::cout<<"block "<<t<<' '<<size(t)<<' '<<restrict_to(all^t).kernel.size()<<'\n';
        }
    }

    bool physical(Word e,Word f,Word b,Word g) const {
        auto letter=[](Word a,Word x,int i){return a&bit(i)?0:x&bit(i)?1:2;};
        for (int d=1;d<p;++d) {
            std::array<int,3> n{};
            for(int i=0;i<p;++i) {
                ++n[(3+letter(e,f,(i+d)%p)-letter(e,f,i))%3];
                ++n[(3+letter(b,g,(i+d)%p)-letter(b,g,i))%3];
            }
            if(n!=std::array<int,3>{2*h-2,2*h,2*h}) return false;
        }
        return true;
    }
    bool exact_skew(Word e,Word c,Word pos) const {
        Word neg=c^pos;
        for(int j=1;j<=p/2;++j) {
            Word a=rot(e,j),b=rot(e,p-j);
            if(size(pos&a)-size(neg&a)!=size(pos&b)-size(neg&b)) return false;
        }
        return true;
    }
};

using Counts=std::array<Word,7>;
struct Short {
    const Ring& r;
    Word t;
    int w;
    Counts common{},switched{};

    Short(const Ring& ring,Word block):r(ring),t(block),w(size(block)) {
        need(t && t<=r.all && w<=r.p/2 && !r.apply(t),"invalid short block");
    }

    void finish(Word e,Word er,Word other,Word c,const Linear& a,Word target,Counts& counts) {
        ++counts[0];
        Word f;
        if (!a.solve(target,f)) return;
        ++counts[1];
        Linear l=r.restrict_to(other);
        a.visit(f,[&](Word part) {
            ++counts[2];
            Word z;
            if (!l.solve(c^r.apply(part),z)) return;
            l.visit(z,[&](Word rest) {
                ++counts[3];
                Word m=part^rest, g=r.multiply(m,r.u);
                need(!(m&e) && !(g&er) && r.apply(m)==c,"broken partition lift");
                std::cout<<"lift "<<t<<' '<<(c==t?'C':'S')<<' '<<e<<' '<<m<<'\n';
                // For a majority E choose the deficient letter as the second color.
                if (size(m)!=2*r.h-1-size(e) || size(g)!=size(m)) return;
                ++counts[4];
                if (!r.exact_skew(e,c,m&c)) return;
                ++counts[5];
                if (!r.physical(e,m,er,g)) return;
                ++counts[6];
                std::cout<<"pair "<<e<<' '<<m<<' '<<er<<' '<<g<<'\n'<<std::flush;
                if (r.p>11) throw std::runtime_error("physical witness, pause");
            });
        });
    }

    // For H supported on T, the columns represent H E* + E H* modulo two.
    // Compute the second bits of T E* and E T* by adding rotated masks.
    void test(Word e,Word er,Word norm,int n) {
        Word other=r.all^e^t;
        if (!other) return;
        Linear a;
        Word x=0,y=0,hi=0;
        for (Word m=t;m;m&=m-1) {
            int j=first(m);
            Word left=r.rot(er,j),right=r.rot(e,r.p-j);
            a.add(bit(j),left^right);
            hi^=(x&left)^(y&right);
            x^=left;
            y^=right;
        }
        need(x==y,"parity mismatch");
        if (!(w%2)) finish(e,er,other,t,a,hi,common);
        if ((n+w)%2) finish(e,er,other,other,a,hi^x^norm^((n%2)?r.all:0),switched);
    }

    void run() {
        Linear l=r.restrict_to(r.all^t);
        int d=int(l.kernel.size());
        Columns reversed, norms;
        for (int i=0;i<d;++i) {
            Word e=l.kernel[i];
            reversed[i]=r.star(e);
            norms[i]=r.multiply(e,reversed[i]);
            need(r.multiply(e,r.u)==reversed[i],"fixed basis");
        }
        Word e=0,er=0,norm=0;
        for (Word i=1;i<bit(d);++i) {
            int j=first(i);
            e ^= l.kernel[j];
            int n=size(e);
            er ^= reversed[j];
            norm ^= norms[j]; // E E* = U E^2 on the fixed subspace.
            if (n==r.h || (n==r.h-1 && !(w%2))) test(e,er,norm,n);
        }
        std::cout<<"done "<<t<<' '<<w<<' '<<d<<' '<<bit(d);
        for (auto v:common) std::cout<<' '<<v;
        for (auto v:switched) std::cout<<' '<<v;
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc>=4,"usage: list PERIOD SUPPORT LIMIT or solve PERIOD SUPPORT");
        Ring r(std::stoi(argv[2]),std::stoull(argv[3]));
        std::string action=argv[1];
        if (argc==5 && action=="list") r.inventory(std::stoi(argv[4]));
        else if (argc==4 && action=="solve") {
            Word mask;
            while (std::cin>>mask) Short(r,mask).run();
            need(std::cin.eof(),"input");
        } else throw std::runtime_error("arguments");
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
