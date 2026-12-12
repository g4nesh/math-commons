// Cross-row reflected color at the quadratic-residue quotient.
// The extra unknown at bit p toggles the principal correction on the second mask.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint64_t;
using Bits = std::uint32_t;
using Counts = std::array<Word,6>;
constexpr int N=60;
using Masks = std::array<Word,N>;
using Vector = std::array<Bits,N>;
Word bit(int j) {return Word{1}<<j;}
int low(Word x) {return __builtin_ctzll(x);}
int size(Word x) {return __builtin_popcountll(x);}
void check(bool ok, const char* why) {if (!ok) throw std::runtime_error(why);}

struct Columns {
    Masks out{}, in{};
    // Return an input combination for a relation, or 0 if independent.
    Word add(Word y, Word x) {
        while (y) {
            int i=low(y);
            if (!out[i]) {
                out[i]=y;
                in[i]=x;
                return 0;
            }
            y ^= out[i];
            x ^= in[i];
        }
        return x;
    }
};

struct Residue {
    int p,h;
    Word all,u=0;
    Masks shifts{};
    explicit Residue(int n):p(n),h((n+1)/3) {
        check(p==11 || p==59,"period");
        all=bit(p)-1;
        for (int j=1;j<p;++j) u |= bit(j*j%p);
        for (int j=0;j<p;++j) shifts[j]=rot(u,j);
        shifts[p]=all;
        check(image(star(u))==1 && image(u)==star(u),"residue product");
    }
    Word rot(Word x, int j) const {return (x<<j&all) | (x>>(p-j));}
    Word star(Word x) const {
        Word y=0;
        for (;x;x &= x-1) y |= bit((p-low(x))%p);
        return y;
    }
    // Multiply a mask by the residue unit and include the principal correction.
    Word image(Word x) const {
        Word y=0;
        for (;x;x &= x-1) y ^= shifts[low(x)];
        return y;
    }
    Word common(Word x) const {return (x&all)^star(image(x));}
    bool exact(Word e,Word f,Word b,Word g) const {
        auto letter=[](Word a, Word x, int j) {return (a&bit(j))?0:(x&bit(j))?1:2;};
        for (int d=1;d<p;++d) {
            std::array<int,3> n{};
            for (int i=0;i<p;++i) {
                int j=(i+d)%p;
                ++n[(letter(e,f,j)+3-letter(e,f,i))%3];
                ++n[(letter(b,g,j)+3-letter(b,g,i))%3];
            }
            if (n!=std::array<int,3>{2*h-2,2*h,2*h}) return false;
        }
        return true;
    }
};

struct Color {
    const Residue& r;
    Word e,b,other;
    int n;
    std::vector<Word> pre, masks, free;
    Masks left,right;
    std::array<Vector,N> pairwise, influence;
    Vector single;
    Counts stats[2]{};
    explicit Color(const Residue& ring,Word color):
        r(ring),e(color),b(r.star(e)),other(r.all^e),n(size(e)) {
        check(e<=r.all && (n==r.h || n==r.h-1) && r.image(e)==b,"color");
    }
    void decompose() {
        // Nullspace in (F,t) of the forbidden output on E*, then the map to C.
        Columns forbidden,projection;
        Word allowed = other | (n==r.h?bit(r.p):0);
        for (Word a=allowed;a;a &= a-1) {
            int j=low(a);
            Word z=forbidden.add(r.shifts[j]&b,bit(j));
            if (!z) continue;
            Word c=r.common(z);
            check(!(c&e) && !r.common(c) && size(c)%2==int(z>>r.p),"fixed block");
            Word v=projection.add(c,z);
            if (!v) {
                pre.push_back(z);
                masks.push_back(c);
            } else {
                check(!(v&~other) && !r.common(v),"kernel");
                free.push_back(v);
            }
        }
        check(free.size()<=30 && masks.size()<=30,"basis size");
    }
    Bits sym(Word x) const {
        Word v=0;
        for (;x;x &= x-1) v ^= left[low(x)]^right[low(x)];
        return Bits(v&(bit(r.p/2+1)-2));
    }
    Bits residue(Word x) const {
        Word c=r.common(x), f=x&r.all;
        Bits v=0;
        for (int j=1;j<=r.p/2;++j) {
            Word s=r.rot(e,j), t=r.rot(e,r.p-j);
            int delta=size(c&s)-size(c&t);
            check(delta%2==0,"skew parity");
            if ((delta/2+size(c&f&(s^t)))%2) v |= Bits(1)<<j;
        }
        return v;
    }
    void prepare() {
        for (int j=0;j<r.p;++j) {
            left[j]=r.rot(b,j);
            right[j]=r.rot(e,r.p-j);
        }
        for (unsigned i=0;i<pre.size();++i) {
            single[i]=residue(pre[i]);
            for (unsigned j=0;j<i;++j) {
                Word diff=(masks[i]&masks[j])^(masks[i]&pre[j])^(masks[j]&pre[i]);
                pairwise[j][i]=pairwise[i][j]=sym(diff);
            }
            pairwise[i][i]=0;
            for (unsigned j=0;j<free.size();++j) influence[i][j]=sym(masks[i]&free[j]);
        }
    }
    void lift(Word z,Word c,Counts& t) const {
        ++t[2];
        Word f=z&r.all, g=r.image(z);
        int dense=int(z>>r.p);
        check(!(e&f) && !(b&g) && r.common(z)==c && !residue(z),"bad lift");
        std::cout<<"lift "<<e<<' '<<c<<' '<<f<<'\n';
        if (size(f)!=2*r.h-1-n || size(g)!=size(f)+dense) return;
        ++t[3];
        Word pos=f&c, neg=c^pos;
        for (int j=1;j<=r.p/2;++j) {
            Word x=r.rot(e,j), y=r.rot(e,r.p-j);
            if (size(pos&x)-size(neg&x)!=size(pos&y)-size(neg&y)) return;
        }
        ++t[4];
        if (r.exact(e,f,b,g)) {
            ++t[5];
            std::cout<<"pair "<<e<<' '<<f<<' '<<b<<' '<<g<<'\n'<<std::flush;
            throw std::runtime_error("exact pair, pause");
        }
    }
    void complete(Word x,Word c,Bits y,const Vector& cols) {
        Counts& t=stats[x>>r.p];
        ++t[0];
        // Each low bit is a lag. The upper half tracks the input combination.
        Word pivots[30]{};
        Vector kernel;
        unsigned k=0;
        for (unsigned j=0;j<free.size();++j) {
            Word a=cols[j]|bit(32+j);
            while (Bits(a)) {
                Word& pivot=pivots[low(a)];
                if (!pivot) {
                    pivot=a;
                    break;
                }
                a ^= pivot;
            }
            if (!Bits(a)) kernel[k++]=Bits(a>>32);
        }
        Word z=y;
        while (Bits(z)) {
            Word a=pivots[low(z)];
            if (!a) return;
            z ^= a;
        }
        ++t[1];
        check(k>=2,"both homogeneous flips");
        Bits comb=Bits(z>>32);
        for (Word i=0;i<bit(k);++i) {
            if (i) comb ^= kernel[low(i)];
            Word fill=x;
            for (Word v=comb;v;v&=v-1) fill ^= free[low(v)];
            lift(fill,c,t);
        }
    }
    void run() {
        decompose();
        prepare();
        Vector columns{};
        Bits y=0;
        Word gray=0,x=0,c=0;
        for (Word i=1;i<bit(pre.size());++i) {
            int j=low(i);
            y ^= single[j];
            for (Word g=gray;g;g &= g-1) y ^= pairwise[j][low(g)];
            x ^= pre[j];
            c ^= masks[j];
            gray ^= bit(j);
            for (unsigned b=0;b<free.size();++b) columns[b] ^= influence[j][b];
            if (c!=other) complete(x,c,y,columns);
        }
        std::cout<<"done "<<e<<' '<<free.size()<<' '<<pre.size();
        for (const Counts& t:stats) for (Word v:t) std::cout<<' '<<v;
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        check(argc==2,"usage: PERIOD < COLORS");
        Residue r(std::stoi(argv[1]));
        Word e;
        while (std::cin>>e) Color(r,e).run();
        check(std::cin.eof(),"bad input");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
