// Hermitian units of weight <= 13. Presolve all two- and three-edge lags over F_3.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Mask = std::uint64_t;
constexpr Mask bit(int j) { return Mask{1} << j; }
int first(Mask a) { return __builtin_ctzll(a); }
void require(bool ok,const char* message) { if (!ok) throw std::runtime_error(message); }
Mask binomial(int n,int k) {
    if (k<0 || k>n) return 0;
    Mask b=1;
    for (int i=1;i<=k;++i) b=b*(n-i+1)/i;
    return b;
}

struct Edge { int head,tail; };
using Row = std::array<int,13>;

struct Labels {
    int p,k;
    std::array<std::array<Edge,13>,30> edges{};
    std::array<int,30> count{};
    std::array<Row,13> basis{};
    Row digits{},witness{};
    std::array<std::vector<int>,13> closing;
    Mask solutions=0;

    // The first label is fixed to 0. Pivot on the largest remaining index.
    void insert(Row eq) {
        for (int j=k-1;j>0;--j) {
            int a=(eq[j]+9)%3;
            if (!a) continue;
            if (!basis[j][j]) {
                for (int t=1;t<=j;++t) basis[j][t]=((eq[t]+9)*a)%3;
                return;
            }
            for (int t=1;t<j;++t) eq[t]=(eq[t]+9-a*basis[j][t])%3;
        }
    }

    bool cancels(int lag) const {
        int value=0;
        for (int j=0;j<count[lag];++j) {
            Edge e=edges[lag][j];
            value ^= 1 + (3+digits[e.head]-digits[e.tail])%3;
        }
        return !value;
    }

    void extend(int j) {
        if (j==k) {
            if (!solutions) witness=digits;
            ++solutions;
            return;
        }
        int start=0,end=3;
        if (basis[j][j]) {
            int sum=0;
            for (int i=1;i<j;++i) sum+=digits[i]*basis[j][i];
            start=(3-sum%3)%3;
            end=start+1;
        }
        for (int v=start;v<end;++v) {
            digits[j]=v;
            bool ok=true;
            for (int t:closing[j]) if (!cancels(t)) { ok=false; break; }
            if (ok) extend(j+1);
        }
    }

    Labels(int prime,int weight,Mask mask):p(prime),k(weight) {
        Row site;
        for (int i=0;i<k;++i) {
            site[i]=first(mask);
            mask &= mask-1;
            for (int j=0;j<i;++j) {
                int d=site[i]-site[j],t=std::min(d,p-d);
                edges[t][count[t]++] = d==t ? Edge{i,j}:Edge{j,i};
            }
        }
        for (int t=1;t<=p/2;++t) {
            int n=count[t];
            if (!n) continue;
            require(n>=2,"missed singleton lag");
            Edge last=edges[t][n-1];
            closing[std::max(last.head,last.tail)].push_back(t);
            if (n>3) continue;
            Row eq{};
            for (int j=0;j<n;++j) {
                Edge e=edges[t][j];
                int sign=(n==2 && j==1) ? -1:1;
                eq[e.head]+=sign;
                eq[e.tail]-=sign;
            }
            insert(eq);
        }
        extend(1);
    }
};

struct Search {
    int p,k,cut;
    std::array<std::array<Mask,59>,59> scaled{};
    std::array<std::vector<Mask>,59> buckets;
    Mask anchored=0,retained=0,orbits=0,support_mass=0,successes=0,normalized=0,total=0;

    Search(int prime,int weight,int left):p(prime),k(weight),cut(left) {
        require(5<=p && p<=59 && 3<=k && k<p && k%2 && k<=13 && cut>=0 && cut<k,"arguments");
        for (int d=2;d*d<=p;++d) require(p%d!=0,"period");
        for (int i=1;i<p;++i)
            for (int j=0;j<p;++j) scaled[i][i*j%p]=bit(j);
    }

    void test(Mask a) {
        ++anchored;
        for (int i=1;i<=p/2;++i) {
            Mask common=a & ((a<<i)|(a>>(p-i)));
            if (common && !(common & (common-1))) return;
        }
        ++retained;
        int stab=0;
        for (Mask s=a&~bit(0);s;s&=s-1) {
            const auto& map=scaled[first(s)];
            Mask b=0;
            for (Mask v=a;v;v&=v-1) b|=map[first(v)];
            if (b<a) return;
            if (b==a) ++stab;
        }
        require(stab>0 && (p-1)%stab==0,"dilation stabilizer");
        ++orbits;
        Mask mass=p*(p-1)/stab;
        support_mass+=mass;
        Labels labels(p,k,a);
        if (!labels.solutions) return;
        ++successes;
        normalized+=labels.solutions;
        total+=3*mass*labels.solutions;
        std::cout<<"unit "<<p<<' '<<k<<' '<<a<<' ';
        for (int j=0;j<k;++j) std::cout<<labels.witness[j];
        std::cout<<'\n';
    }

    // Enumerate one half in order of increasing binary masks (fixed popcount).
    template<class Visit>
    void generate(const std::vector<int>& sites,int n,Visit visit) {
        int width=int(sites.size());
        if (n>width) return;
        Mask count=0;
        for (Mask x=bit(n)-1;x<bit(width);) {
            int sum=0;
            Mask a=0;
            for (Mask y=x;y;y&=y-1) {
                int j=sites[first(y)];
                a|=bit(j);
                sum+=j;
            }
            visit(sum%p,a);
            ++count;
            if (!x) break;
            Mask low=x&-x, next=x+low;
            x=next|(((next^x)>>2)/low);
        }
        require(count==binomial(width,n),"half coverage");
    }

    void run() {
        std::vector<int> small,large;
        for (int j=0;j<p;++j) if (j!=1) (j<p/2 ? small:large).push_back(j);
        int s=cut,l=k-1-cut;
        if (binomial(int(small.size()),s)>binomial(int(large.size()),l)) {
            small.swap(large);
            std::swap(s,l);
        }
        generate(small,s,[&](int j,Mask a){ buckets[j].push_back(a); });
        generate(large,l,[&](int j,Mask a){
            for (Mask b:buckets[p-1-j]) test(a|b|bit(1));
        });
        std::cout<<"cut "<<p<<' '<<k<<' '<<cut<<' '<<anchored<<' '<<retained<<' '<<orbits<<' '
                 <<support_mass<<' '<<successes<<' '<<normalized<<' '<<total<<'\n';
    }
};
}

int main(int argc,char** argv) {
    try {
        require(argc==4,"use PERIOD WEIGHT CUT");
        Search(std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3])).run();
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
