// Affine equivalence of different labels with a nontrivial multiplier.
// Coordinates are reordered for the prefix search. Output masks use physical sites.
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

struct Record {
    int p,m,h,s,inv,e,a,b,first_coset,zero,limit;
    int lower;
    W all,qr=0,lead;
    int ord[59],slot[59];
    std::array<Space,60> stack;
    W nodes=0,leaves=0,scanned=0,disjoint=0,sizes=0,matched=0,real=0,pairs=0;
    Record(int prime,int multiplier,int n,int dflag,int tflag,int lead_sign,int origin,int cutoff):
        p(prime),m(p/2),h((p+1)/3),s(multiplier),e(n),a(dflag),b(tflag),
        first_coset(lead_sign),zero(origin),limit(cutoff) {
        need(p==11 || p==59,"period");
        need(1<s && s<p-1 && (first_coset==1 || first_coset==-1),"multiplier");
        need((e==h || (e==h-1 && a && b)) && 0<=a && a<=1 && 0<=b && b<=1,
             "color sizes");
        need((zero==0 || zero==1) && limit>=1 && limit<=16,"prefix");
        all=bit(p)-1;
        lead=bit(m+1)-2;
        lower=(e-zero+1+(first_coset==-1))/2;
        for (inv=1;inv<p && inv*s%p!=1;++inv) {}
        need(inv<p,"inverse");
        for (int j=1;j<p;++j) qr |= bit(j*j%p);
        int gen = (qr&bit(s)) ? s : s*s%p;
        ord[0]=slot[0]=0;
        W seen=1;
        int x=(p+first_coset)%p;
        for (int j=1;j<=m;++j) {
            ord[j]=x;
            // Scan the second orbit with stride four.
            ord[m+1+(j-1)*4%m]=p-x;
            seen |= bit(x)|bit(p-x);
            x=(x*gen)%p;
        }
        need(seen==all,"orbits");
        for (int j=0;j<p;++j) slot[ord[j]]=j;
    }
    W unpack(W x) const {
        W v=0;
        for (;x;x &= x-1) v|=bit(ord[first(x)]);
        return v;
    }
    W dilate(W x,int j) const {
        W v=0;
        for (;x;x &= x-1) v|=bit(j*first(x)%p);
        return v;
    }
    W rotate(W x,int j) const {return ((x<<j)&all) | (x>>(p-j));}
    Triple column(int j) const {
        Triple v{bit(j),0,0};
        for (W q=qr;q;q &= q-1) {
            int k=first(q);
            v.d |= bit(slot[(s*ord[j]+p-k)%p]);
            v.t |= bit(slot[inv*(ord[j]+k)%p]);
        }
        return v;
    }
    bool canonical(W x) const {
        int n=size(x&lead);
        if (n<lower) return false;
        int sum=0;
        for (int j=1;j<m;++j) {
            sum+=int(x>>j&1);
            if (m*sum<=n*j) return false;
        }
        return true;
    }
    void test(Triple x) {
        ++matched;
        W E=unpack(x.e),D=unpack(x.d),B=dilate(E,s),G=dilate(unpack(x.t),s);
        std::cout<<"triple "<<E<<' '<<D<<' '<<B<<' '<<G<<'\n';
        W firstrow[]={E,D,all^E^D}, secondrow[]={G,B,all^G^B};
        bool full=true;
        for (int k=1;k<=m;++k) {
            int equal=0,up=0;
            for (int i=0;i<3;++i) {
                W left=rotate(firstrow[i],k),right=rotate(secondrow[i],k);
                equal+=size(left&firstrow[i])+size(right&secondrow[i]);
                up+=size(left&firstrow[(i+1)%3])+size(right&secondrow[(i+1)%3]);
            }
            if (equal!=2*h-2) return;
            if (up!=2*h) full=false;
        }
        ++real;
        if (full) {
            ++pairs;
            std::cout<<"pair "<<E<<' '<<D<<' '<<B<<' '<<G<<'\n'<<std::flush;
            if (p==59) throw std::runtime_error("exact witness, pause");
        }
    }
    void scan(const Space& v) {
        ++leaves;
        scanned+=bit(v.n);
        Triple x=v.base;
        int wd=e==h?h-a:h,wt=e==h?h-b:h;
        for (W j=0;j<bit(v.n);++j) {
            if (j) x.add(v.basis[first(j)]);
            if ((x.d|x.t)&x.e) continue;
            ++disjoint;
            if (size(x.e)!=e || size(x.d)!=wd || size(x.t)!=wt) continue;
            ++sizes;
            if (canonical(x.e)) test(x);
        }
    }
    void descend(int pos,int count,int upper) {
        ++nodes;
        Space& v=stack[pos];
        if (v.n<=limit) {
            scan(v);
            return;
        }
        need(pos<p,"prefix too long");
        W mark=bit(pos);
        for (int t=0;t<=1;++t) {
            int next=count+t, top=upper;
            if (next>e-zero || next+p-pos-1<e-zero) continue;
            if (pos<m) {
                int bound=(m*next-1)/pos;
                if (next==0 || bound<lower || next>bound) continue;
                if (bound<top) top=bound;
                if (next>top || next+m-pos<lower) continue;
            } else if (pos==m && (next<lower || next>top)) continue;
            Space& child=stack[pos+1];
            child.copy(v);
            if (child.set(0,mark,t) && (!t || (child.set(1,mark,false) && child.set(2,mark,false))))
                descend(pos+1,next,top);
        }
    }
    void run() {
        Space& v=stack[1];
        v.base={0,a?all:0,b?all:0};
        Triple last=column(p-1);
        if (zero) v.base.add(column(0));
        if ((e-zero)%2) v.base.add(last);
        v.n=0;
        for (int j=1;j<p-1;++j) {
            Triple x=column(j);
            x.add(last);
            v.basis[v.n++]=x;
        }
        if (!zero || (v.set(1,1,false) && v.set(2,1,false)))
            descend(1,0,e-zero);
        std::cout<<"done "<<p<<' '<<s<<' '<<e<<' '<<a<<' '<<b<<' '<<first_coset<<' '
                 <<zero<<' '<<limit<<' '<<nodes<<' '<<leaves<<' '<<scanned<<' '<<disjoint
                 <<' '<<sizes<<' '<<matched<<' '<<real<<' '<<pairs<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==9,"usage: P MULT SIZE DFLAG TFLAG COSET ORIGIN CUTOFF");
        Record(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]),
               std::stoi(argv[5]),std::stoi(argv[6]),std::stoi(argv[7]),std::stoi(argv[8])).run();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
