// Short translations with corresponding labels. D marks the sites where
// the first color changes. Every other change switches colors 1 and 2.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using W = std::uint64_t;
W bit(int i) {return W(1)<<i;}
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
void need(bool ok,const char* reason) {if (!ok) throw std::runtime_error(reason);}

struct Record {W key,pick,site;};
struct Search {
    int p,h,w,rmax;
    W v,m,all;
    std::array<W,59> col{};
    W centered=0;
    std::array<W,2> accepted{};
    std::array<std::array<W,6>,6> counts{};

    Search(int n,W u,W inverse,int width,int limit):
          p(n),h((p+1)/3),w(width),rmax(limit),v(u),m(inverse) {
        need((p==11 || p==53 || p==59) && (w==2 || w==4 || w==6),"scope");
        need(w/2<=rmax && rmax<=5,"residual bound");
        all=bit(p)-1;
        need(v>0 && v<=all && m<=all && !(wt(m)&1),"parameters");
        for (int j=0;j<p;++j) {
            col[j]=rotate(m,j);
            need(wt(v&rotate(v,j))%2==(j==0),"unitary");
        }
        need((m^image(m,v))==(all^1),"inverse");
    }
    W rotate(W x,int i) const {return (x<<i&all)|(x>>(p-i));}
    W image(W x,W op) const {
        W z=0;
        for (;x;x &= x-1) z ^= rotate(op,low(x));
        return z;
    }
    W e,b,d,area,offset;
    struct Elimination {
        std::array<Record,6> basis{};
        std::array<W,64> kernel{};
        int rank=0,n=1;
        Record reduce(Record a) const {
            for (int i=0;i<rank;++i)
                if (basis[i].site&a.key) {
                    a.key ^= basis[i].key;
                    a.pick ^= basis[i].pick;
                }
            return a;
        }
        void insert(W key,W site) {
            Record a=reduce({key,site,0});
            if (a.key) {
                a.site=a.key&-a.key;
                basis[rank++]=a;
            } else {
                for (int i=0;i<n;++i) kernel[i+n]=kernel[i]^a.pick;
                n*=2;
            }
        }
    } elim;
    void finish(W t,W outside,int r) {
        auto& row=counts[r];
        ++row[1];
        int length=wt(t)+r;
        if (length<w || w-wt(t)+r<w || length%2) return;
        ++row[2];
        W f=offset^image(t|outside,m),g=f^t^outside;
        need(!(e&f || b&g),"disjointness");
        if (wt(f)!=2*h-1-wt(e) || wt(g)!=wt(f)) return;
        ++row[3];
        need(image(f,v)==g && image(e,v)==b,"forward images");
        std::cout<<"word "<<d<<' '<<e<<' '<<f<<' '<<t<<' '<<outside<<'\n';
        for (int j=1;j<=p/2;++j)
            if (wt(rotate(e,j)&f)+wt(rotate(b,j)&g)!=wt(rotate(f,j)&e)+wt(rotate(g,j)&b))
                return;
        ++row[4];
        for (int j=1;j<=p/2;++j) {
            int hits=0;
            for (W x:{e,f,all^e^f,b,g,all^b^g}) hits+=wt(rotate(x,j)&x);
            if (hits!=2*h-2) return;
        }
        ++row[5];
        std::cout<<"pair "<<d<<' '<<e<<' '<<f<<' '<<t<<' '<<outside<<'\n'<<std::flush;
        if (p>11) throw std::runtime_error("physical witness, pause");
    }
    void match(W pick,W outside,int r) {
        ++counts[r][0];
        for (int i=0;i<elim.n;++i) finish(pick^elim.kernel[i],outside,r);
    }
    static constexpr int lg=12;
    std::array<int,1<<lg> head;
    struct Link {Record item;int next;};
    std::array<Link,1711> pairs;
    static int hash(W x) {return int((x*W(0x9e3779b97f4a7c15ULL))>>(64-lg));}
    void query(Record first,W through,int r) {
        for (int j=head[hash(first.key)];j!=-1;j=pairs[j].next) {
            auto& y=pairs[j].item;
            if (first.key==y.key && !(y.site&through))
                match(first.pick^y.pick,first.site|y.site,r);
        }
    }
    void complete() {
        area=e|b;
        offset=wt(e)==h?all:0;
        elim.rank=0;
        elim.n=1;
        for (W t=d;t;t &= t-1) {
            int j=low(t);
            elim.insert((col[j]&area)^(b&bit(j)),bit(j));
        }
        Record target=elim.reduce({offset&area,0,0});
        need(target.key==0,"complement identity");
        std::array<Record,59> sites;
        int n=0;
        for (W t=all^area;t;t &= t-1) {
            int j=low(t);
            sites[n++]=elim.reduce({col[j]&area,0,bit(j)});
        }
        int width=w/2;
        std::fill(head.begin(),head.end(),-1);
        int size=0;
        for (int i=0;i<n;++i) {
            auto x=sites[i];
            if (width==1 && x.key==target.key) match(x.pick^target.pick,x.site,1);
            for (int j=i+1;j<n;++j) {
                auto y=sites[j];
                W key=x.key^y.key;
                int slot=hash(key);
                pairs[size]={{key,x.pick^y.pick,x.site|y.site},head[slot]};
                head[slot]=size++;
            }
        }
        if (width<=2 && rmax>=2) query(target,0,2);
        if (rmax<3) return;
        for (int i=0;i<n-2;++i) {
            auto a=sites[i];
            a.pick ^= target.pick;
            query(a,2*a.site-1,3);
            if (rmax<4) continue;
            for (int j=i+1;j<n-2;++j) {
                Record t={a.key^sites[j].key,a.pick^sites[j].pick,a.site|sites[j].site};
                query(t,2*sites[j].site-1,4);
                if (rmax<5) continue;
                for (int k=j+1;k<n-2;++k) {
                    Record q={t.key^sites[k].key,t.pick^sites[k].pick,t.site|sites[k].site};
                    query(q,2*sites[k].site-1,5);
                }
            }
        }
    }
    void visit(int start,int remaining,int sum,W delta,W value) {
        if (remaining==1) {
            int last=(p-sum%p)%p;
            if (last<start) return;
            ++centered;
            d=delta|bit(last);
            e=value^col[last];
            if (wt(e)==p-h+1) e ^= all;
            else if (wt(e)!=h) return;
            b=e^d;
            if (wt(e)!=wt(b)) return;
            ++accepted[wt(e)==h];
            complete();
        } else {
            for (int i=start;i<=p-remaining;++i)
                visit(i+1,remaining-1,sum+i,delta|bit(i),value^col[i]);
        }
    }
    void run() {
        visit(0,w,0,0,0);
        std::cout<<"done "<<p<<' '<<v<<' '<<m<<' '<<w<<' '<<rmax<<' '<<centered
                 <<' '<<accepted[0]<<' '<<accepted[1];
        for (int r=w/2;r<=rmax;++r) for (W n:counts[r]) std::cout<<' '<<n;
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==6,"usage: PERIOD V INVERSE WIDTH MAX_EXTRA");
        Search(std::stoi(argv[1]),std::stoull(argv[2]),std::stoull(argv[3]),
               std::stoi(argv[4]),std::stoi(argv[5])).run();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
