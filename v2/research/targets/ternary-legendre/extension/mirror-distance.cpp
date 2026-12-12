// Compare X with the plain reversal of Y for a fixed binary quotient.
// The nonzero color differences are the three words of a two-dimensional code.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using W = std::uint64_t;
using Words = std::array<W,59>;
using Colors = std::array<W,3>;
W bit(int j) {return W(1)<<j;}
int low(W x) {return __builtin_ctzll(x);}
int wt(W x) {return __builtin_popcountll(x);}
void need(bool ok,const char* msg) {if (!ok) throw std::runtime_error(msg);}

struct Linear {
    Words pivot{},pre{};
    std::vector<W> kernel;
    void add(W x,W y) {
        while (y) {
            int j=low(y);
            if (!pivot[j]) {
                pivot[j]=y;
                pre[j]=x;
                return;
            }
            x ^= pre[j];
            y ^= pivot[j];
        }
        kernel.push_back(x);
    }
    bool solve(W y,W& x) const {
        x=0;
        while (y) {
            int j=low(y);
            if (!pivot[j]) return false;
            x ^= pre[j];
            y ^= pivot[j];
        }
        return true;
    }
};

struct Ring {
    int p,h;
    W u,all;
    Words k{};
    Ring(int n,W mask):p(n),h((n+1)/3),u(mask) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(u && u<=all,"support");
        for (int i=0;i<p;++i) {
            W v=rotate(u,i);
            need(wt(v&u)%2==(i==0),"unitary");
            k[i]=bit(i);
            for (;v;v &= v-1) k[i] ^= bit((p-low(v))%p);
        }
    }
    W rotate(W x,int j) const {return ((x<<j)&all)|(x>>(p-j));}
    W apply(W x) const {
        W y=0;
        for (;x;x &= x-1) y ^= k[low(x)];
        return y;
    }
    int skew(W a,W b,int j) const {
        return wt(rotate(a,j)&b)-wt(rotate(b,j)&a);
    }
};

struct Table {
    // Seven low-to-high blocks cover 63 bits.
    W data[7][512];
    void init(const Words& coeff) {
        for (int i=0;i<7;++i) {
            auto a=data[i];
            a[0]=0;
            for (int b=1;b<512;b<<=1) {
                int at=9*i+low(b);
                W v=at<59?coeff[at]:0;
                for (int j=0;j<b;++j) a[j+b]=a[j]+v;
            }
        }
    }
    W eval(W x) const {
        W out=0;
        for (int i=0;i<7;++i) out += data[i][(x>>(9*i))&511];
        return out;
    }
};

struct Record {W value,mask;int next;};

struct Plane {
    const Ring& r;
    Colors d;
    W changed,rest,limit;
    int mode,lg;
    Linear l;
    std::vector<Record> records;
    std::vector<int> head;
    Table first,second;
    std::array<W,9> totals{};

    Plane(const Ring& ring,W x,W y,int selector):r(ring),d{x,y,x^y},changed(x|y),
          rest(r.all^changed),mode(selector) {
        need(mode==0 || mode==1,"direction");
        need(changed<=r.all && wt(changed)<=14 && wt(changed)%2==0,"distance");
        for (W mask:d)
            need(mask && wt(mask)%2==0 && !r.apply(mask),"nonzero even fixed difference");
        for (W m=rest;m;m &= m-1) l.add(bit(low(m)),r.k[low(m)]);
        lg=std::min(17,std::max(1,int(l.kernel.size())));
        limit=bit(int(l.kernel.size()));
        records.reserve(limit);
        head.resize(1<<lg);
    }
    int bucket(W x) const {
        return int((x*W(0x9e3779b97f4a7c15ULL))>>(64-lg));
    }
    void full(const Colors& a,const Colors& b,W f,W g) {
        if (f&g) return;
        Colors x{a[0]|f,a[1]|g,a[2]|(rest^f^g)};
        Colors y{b[0]|f,b[1]|g,b[2]|(rest^f^g)};
        if (wt(x[2])<r.h-1 || wt(x[2])>r.h) return;
        ++totals[6];
        for (int i=0;i<3;++i)
            need(r.apply(x[i])==d[i] && (x[i]^y[i])==d[i] && wt(x[i])==wt(y[i]),
                 "mask reconstruction");
        for (int i=0;i<std::min(9,r.p/2);++i) {
            int j=mode?r.p/2-i:i+1;
            need(r.skew(x[0],x[1],j)==r.skew(y[0],y[1],j),"packed skew");
        }
        for (int j=1;j<=r.p/2;++j)
            if (r.skew(x[0],x[1],j)!=r.skew(y[0],y[1],j)) return;
        ++totals[7];
        std::cout<<"skew "<<d[0]<<' '<<d[1]<<' '<<x[0]<<' '<<x[1]<<'\n';
        for (int j=1;j<=r.p/2;++j) {
            int equal=0;
            for (int i=0;i<3;++i)
                equal+=wt(r.rotate(x[i],j)&x[i])+wt(r.rotate(y[i],j)&y[i]);
            if (equal!=2*r.h-2) return;
        }
        ++totals[8];
        std::cout<<"pair "<<d[0]<<' '<<d[1]<<' '<<x[0]<<' '<<x[1]<<'\n'<<std::flush;
        if (r.p>11) throw std::runtime_error("physical pair, pause");
    }
    // For common sites, the alternating correlation cancels between the two rows.
    // Encode the remaining linear equation for up to nine lags in base 128.
    W prepare(const Colors& a,const Colors& b) {
        Words left{},right{};
        W target=0;
        for (int i=0;i<std::min(9,r.p/2);++i) {
            int j=mode?r.p/2-i:i+1;
            int shift=7*i;
            target+=W(r.skew(b[0],b[1],j)-r.skew(a[0],a[1],j))<<shift;
            for (W m=rest;m;m &= m-1) {
                int q=low(m);
                W at=bit(q);
                left[q]+=W(r.skew(at,a[1],j)-r.skew(at,b[1],j))<<shift;
                right[q]+=W(r.skew(a[0],at,j)-r.skew(b[0],at,j))<<shift;
            }
        }
        first.init(left);
        second.init(right);
        return target;
    }
    void join(const Colors& a,const Colors& b,W f,W g) {
        W target=prepare(a,b);
        records.clear();
        std::fill(head.begin(),head.end(),-1);
        totals[3]+=limit;
        for (W i=0;i<limit;++i) {
            if (i) f ^= l.kernel[low(i)];
            int n=wt(f|a[0]);
            if (n<r.h-1 || n>r.h) continue;
            ++totals[4];
            W value=first.eval(f);
            int j=bucket(value);
            records.push_back({value,f,head[j]});
            head[j]=int(records.size())-1;
        }
        for (W i=0;i<limit;++i) {
            if (i) g ^= l.kernel[low(i)];
            int n=wt(g|a[1]);
            if (n<r.h-1 || n>r.h) continue;
            ++totals[5];
            W wanted=target-second.eval(g);
            for (int j=head[bucket(wanted)];j!=-1;j=records[j].next)
                if (records[j].value==wanted) full(a,b,records[j].mask,g);
        }
    }
    void run() {
        for (W i=0;i<bit(wt(changed));++i) {
            ++totals[0];
            Colors a{},b{};
            int j=0;
            for (W m=changed;m;m &= m-1) {
                W at=bit(low(m));
                int x=d[0]&at?0:1, y=d[2]&at?2:1;
                if (i&bit(j)) std::swap(x,y);
                ++j;
                a[x]|=at;
                b[y]|=at;
            }
            if (wt(a[0])!=wt(b[0]) || wt(a[1])!=wt(b[1])) continue;
            ++totals[1];
            W f,g;
            if (!l.solve(d[0]^r.apply(a[0]),f) || !l.solve(d[1]^r.apply(a[1]),g)) continue;
            ++totals[2];
            join(a,b,f,g);
        }
        std::cout<<"done "<<d[0]<<' '<<d[1]<<' '<<l.kernel.size();
        for (W n:totals) std::cout<<' '<<n;
        std::cout<<'\n';
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: PERIOD SUPPORT MODE < PLANES");
        Ring r(std::stoi(argv[1]),std::stoull(argv[2]));
        int mode=std::stoi(argv[3]);
        W x,y;
        while (std::cin>>x) {
            need(bool(std::cin>>y),"second word");
            Plane(r,x,y,mode).run();
        }
        need(std::cin.eof(),"invalid plane input");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
