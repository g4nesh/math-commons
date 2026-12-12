// Differently named, translated majority colors of a binary quotient.
// E is shared. Its inverse and forward images D,T complete both words.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Mask = std::uint64_t;
using Triple = std::array<Mask,3>;
Mask bit(int i) {return Mask(1)<<i;}
int first(Mask x) {return __builtin_ctzll(x);}
int weight(Mask x) {return __builtin_popcountll(x);}
void need(bool flag,const char* message) {if (!flag) throw std::runtime_error(message);}
void add(Triple& x,const Triple& y) {
    for (int i=0;i<3;++i) x[i]^=y[i];
}

struct Space {
    Triple seed;
    int dim;
    std::array<Triple,59> basis;
    void copy(const Space& old) {
        seed=old.seed;
        dim=old.dim;
        for (int i=0;i<dim;++i) basis[i]=old.basis[i];
    }
    bool require(int k,Mask site,bool selected) {
        bool change=bool(seed[k]&site)!=selected;
        for (int j=dim-1;j>=0;--j) {
            if (!(basis[j][k]&site)) continue;
            Triple pivot=basis[j];
            basis[j]=basis[--dim];
            if (change) add(seed,pivot);
            for (int i=0;i<j;++i)
                if (basis[i][k]&site) add(basis[i],pivot);
            return true;
        }
        return !change;
    }
};

struct Solver {
    int p,h,limit;
    Mask all,v,inverse=0;
    std::array<Space,60> levels;
    Mask nodes=0,leaves=0,visits=0,disjoint=0,sized=0,canonical=0,skew=0,pairs=0;
    Solver(int n,Mask u,int cutoff):p(n),h((n+1)/3),limit(cutoff),v(u) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(0<v && v<=all && limit>0 && limit<=16,"arguments");
        for (Mask m=v;m;m &= m-1) inverse|=bit((p-first(m))%p);
        need(image(v,inverse)==1 && (p<53 || weight(v)==13),"binary unit");
    }
    Mask rot(Mask x,int d) const {return (x<<d&all)|(x>>(p-d));}
    Mask image(Mask x,Mask op) const {
        Mask value=0;
        for (;x;x &= x-1) value ^= rot(op,first(x));
        return value;
    }
    bool dense(Mask m) const {
        int z=0;
        for (int i=1;i<p;++i) {
            z+=m&1;
            if (p*z<=i*h) return false;
            m>>=1;
        }
        return true;
    }
    void check(const Triple& word) {
        auto [e,d,t]=word;
        need(image(e,inverse)==d && image(e,v)==t,"assignment");
        ++canonical;
        std::cout<<"triple "<<e<<' '<<d<<' '<<t<<'\n';
        for (int j=1;j<=p/2;++j) {
            Mask a=rot(e,j),b=rot(e,p-j);
            if (weight(a&d)-weight(a&t)!=weight(b&d)-weight(b&t)) return;
        }
        ++skew;
        for (int j=1;j<=p/2;++j) {
            int total=0;
            for (Mask c:{e,d,all^e^d,t,e,all^e^t}) total+=weight(rot(c,j)&c);
            if (total!=2*h-2) return;
        }
        ++pairs;
        std::cout<<"pair "<<e<<' '<<d<<' '<<t<<'\n'<<std::flush;
        if (p>=53) throw std::runtime_error("exact witness, pause");
    }
    void finish(const Space& s) {
        ++leaves;
        visits+=bit(s.dim);
        Triple x=s.seed;
        for (Mask i=0;i<bit(s.dim);++i) {
            if (i) add(x,s.basis[first(i)]);
            if (x[0]&(x[1]|x[2])) continue;
            ++disjoint;
            if (weight(x[0])!=h || weight(x[1])!=h || weight(x[2])!=h) continue;
            ++sized;
            if (dense(x[0])) check(x);
        }
    }
    void visit(int pos,int count) {
        ++nodes;
        const auto& s=levels[pos];
        if (s.dim<=limit) {
            finish(s);
            return;
        }
        need(pos<p,"undetermined bits after a full word");
        Mask site=bit(pos);
        auto& child=levels[pos+1];
        if (count*p>(pos+1)*h && count+p-pos-1>=h) {
            child.copy(s);
            if (child.require(0,site,false)) visit(pos+1,count);
        }
        if (count<h && ((count+1)*p>(pos+1)*h || pos+1==p)) {
            child.copy(s);
            if (child.require(0,site,true) && child.require(1,site,false) && child.require(2,site,false))
                visit(pos+1,count+1);
        }
    }
    void run() {
        // All even E, with basis vectors toggling site j and the final site.
        auto& root=levels[0];
        root.dim=p-1;
        root.seed={0,0,0};
        for (int j=0;j<p-1;++j)
            root.basis[j]={bit(j)^bit(p-1),rot(inverse,j)^rot(inverse,p-1),rot(v,j)^rot(v,p-1)};
        visit(0,0);
        std::cout<<"done "<<p<<' '<<v<<' '<<limit;
        for (Mask k:{nodes,leaves,visits,disjoint,sized,canonical,skew,pairs}) std::cout<<' '<<k;
        std::cout<<'\n';
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD MASK CUTOFF");
        Solver(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3])).run();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
