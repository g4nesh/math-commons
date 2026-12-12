// A translated color in the equal-shift branch at 59.
// Search E, its inverse image D, and its forward image T as one affine space.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using W = std::uint64_t;
W bit(int j) {return W(1)<<j;}
int first(W x) {return __builtin_ctzll(x);}
int size(W x) {return __builtin_popcountll(x);}
void need(bool ok,const char* message) {if (!ok) throw std::runtime_error(message);}

struct Triple {
    W e,d,t;
    void add(Triple y) { e ^= y.e; d ^= y.d; t ^= y.t; }
    W get(int k) const { return k==0 ? e : k==1 ? d : t; }
};
struct Space {
    Triple base;
    std::array<Triple,59> basis;
    int n;
    void copy(const Space& other) {
        n=other.n;
        base=other.base;
        for (int j=0;j<n;++j) basis[j]=other.basis[j];
    }
    bool set(int k,W site,bool value) {
        for (int j=n-1;j>=0;--j) {
            if (!(basis[j].get(k)&site)) continue;
            Triple pivot=basis[j];
            basis[j]=basis[--n];
            if (bool(base.get(k)&site)!=value) base.add(pivot);
            // Higher indexed columns already vanish here.
            for (int i=0;i<j;++i)
                if (basis[i].get(k)&site) basis[i].add(pivot);
            return true;
        }
        return bool(base.get(k)&site)==value;
    }
};

struct Search {
    int p,h,orientation,e,a,b,limit;
    W all,forward=0,backward=0;
    std::array<Space,60> stack;
    W nodes=0,cuts=0,reviewed=0,no_overlap=0,correct=0,balanced=0,skew=0,pairs=0;
    Search(int n,int sign,int weight,int inverse_flag,int forward_flag,int cutoff):
        p(n),h((n+1)/3),orientation(sign),e(weight),a(inverse_flag),b(forward_flag),limit(cutoff) {
        need(p==11 || p==59,"period");
        need((sign==1 || sign==-1) && (a==0 || a==1) && (b==0 || b==1),"flags");
        need((e==h || (e==h-1 && a && b)) && limit>=1 && limit<=16,"parameters");
        all=bit(p)-1;
        for (int i=1;i<p;++i) {
            int j=(1+p*p+sign*i*i)%p;
            forward |= bit(j);
            backward |= bit((p-j)%p);
        }
        need(product(forward,backward)==1,"unitary operator");
    }
    W rot(W x,int j) const {return (x<<j&all) | (x>>(p-j));}
    W product(W x,W v) const {
        W out=0;
        for (;x;x &= x-1) out ^= rot(v,first(x));
        return out;
    }
    bool canonical(W x) const {
        int weight=0;
        for (int i=1;i<p;++i) {
            weight+=x&1;
            if (weight*p<=i*e) return false;
            x>>=1;
        }
        return true;
    }
    bool physical(Triple x) const {
        auto digit=[](W mask,W color,int j) {return mask&bit(j)?0:color&bit(j)?1:2;};
        for (int j=1;j<p;++j) {
            std::array<int,3> values{};
            for (int i=0;i<p;++i) {
                int k=(i+j)%p;
                ++values[(digit(x.e,x.d,k)+3-digit(x.e,x.d,i))%3];
                ++values[(digit(x.t,x.e,k)+3-digit(x.t,x.e,i))%3];
            }
            if (values!=std::array<int,3>{2*h-2,2*h,2*h}) return false;
        }
        return true;
    }
    void candidate(Triple x) {
        ++balanced;
        need((product(x.e,backward)^(a?all:0))==x.d &&
             (product(x.e,forward)^(b?all:0))==x.t, "image check");
        std::cout<<"triple "<<x.e<<' '<<x.d<<' '<<x.t<<'\n';
        for (int j=1;j<=p/2;++j) {
            W left=rot(x.e,j),right=rot(x.e,p-j);
            if (size(left&x.d)-size(left&x.t)!=size(right&x.d)-size(right&x.t)) return;
        }
        ++skew;
        if (physical(x)) {
            std::cout<<"pair "<<x.e<<' '<<x.d<<' '<<x.t<<'\n'<<std::flush;
            ++pairs;
            if (p==59) throw std::runtime_error("exact witness, pause");
        }
    }
    void scan(const Space& s) {
        ++cuts;
        reviewed+=bit(s.n);
        Triple x=s.base;
        int wd=(e==h?h-a:h);
        int wt=(e==h?h-b:h);
        for (W j=0;j<bit(s.n);++j) {
            if (j) x.add(s.basis[first(j)]);
            if ((x.d|x.t)&x.e) continue;
            ++no_overlap;
            if (size(x.e)!=e || size(x.d)!=wd || size(x.t)!=wt) continue;
            ++correct;
            if (canonical(x.e)) candidate(x);
        }
    }
    void branch(int pos,int count) {
        ++nodes;
        Space& s=stack[pos];
        if (s.n<=limit) {
            scan(s);
            return;
        }
        need(pos<p,"nontrivial space after full prefix");
        W at=bit(pos);
        Space& child=stack[pos+1];
        if (count*p>(pos+1)*e && count+p-pos-1>=e) {
            child.copy(s);
            if (child.set(0,at,false)) branch(pos+1,count);
        }
        if (count<e && ((count+1)*p>(pos+1)*e || pos==p-1)) {
            child.copy(s);
            if (child.set(0,at,true) && child.set(1,at,false) && child.set(2,at,false))
                branch(pos+1,count+1);
        }
    }
    void run() {
        Space& s=stack[0];
        Triple last{bit(p-1),rot(backward,p-1),rot(forward,p-1)};
        s.base=Triple{0,a?all:0,b?all:0};
        if (e%2) s.base.add(last);
        s.n=p-1;
        for (int j=0;j<s.n;++j) {
            s.basis[j]=Triple{bit(j),rot(backward,j),rot(forward,j)};
            s.basis[j].add(last);
        }
        branch(0,0);
        std::cout<<"done "<<p<<' '<<orientation<<' '<<e<<' '<<a<<' '<<b<<' '<<limit<<' '
                 <<nodes<<' '<<cuts<<' '<<reviewed<<' '<<no_overlap<<' '<<correct<<' '
                 <<balanced<<' '<<skew<<' '<<pairs<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==7,"usage: PERIOD SIGN SIZE INVERSE_BIT FORWARD_BIT CUTOFF");
        Search(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),
               std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6])).run();
    } catch (const std::exception& err) {
        std::cerr<<err.what()<<'\n';
        return 1;
    }
}
