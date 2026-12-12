// Complete a marked color A and its binary image B. The independent join
// matches unrestricted assignments on two disjoint sets of input positions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using W = std::uint64_t;
W bit(int j) {return W(1)<<j;}
int low(W x) {return __builtin_ctzll(x);}
int wt(W x) {return __builtin_popcountll(x);}
void need(bool ok,const char* reason) {if (!ok) throw std::runtime_error(reason);}
struct Pair {
    W f=0,g=0;
    void add(Pair other) {f^=other.f;g^=other.g;}
};
struct Rule {W same_x,same_y,x1,x2,y1,y2;};

struct Operator {
    int p,h;
    W all;
    std::array<W,59> columns{};
    Operator(int n,W u):p(n),h((n+1)/3) {
        need(p==5 || p==11 || p==53 || p==59,"period");
        all=bit(p)-1;
        need(u>0 && u<=all && (p<53 || wt(u)==13),"operator");
        for (int i=0;i<p;++i) {
            columns[i]=rotate(u,i);
            need(wt(columns[i]&u)%2==(i==0),"unitarity");
        }
    }
    W rotate(W x,int i) const {return ((x<<i)&all)|(x>>(p-i));}
    W image(W x) const {
        W g=0;
        for (;x;x &= x-1) g ^= columns[low(x)];
        return g;
    }
};

struct Case {
    const Operator& op;
    int p,h,k,t;
    W a,b,sites;
    std::array<Rule,30> rule{};
    std::array<W,32> cnt{};
    Case(const Operator& r,W x):op(r),p(r.p),h(r.h),k(wt(x)),t(2*h-1-k),a(x) {
        need(a<=op.all && (k==h || k==h-1),"marked color");
        b=op.image(a);
        need(wt(b)==k,"marked image");
        sites=op.all^a;
        if (k==h-1) sites &= sites-1;  // Exchange the two majority names.
        need(wt(sites)==2*h-1,"site count");
        for (int j=1;j<=p/2;++j)
            rule[j]={a^op.rotate(a,j),b^op.rotate(b,j),
                     op.rotate(a,j),op.rotate(a,p-j),op.rotate(b,j),op.rotate(b,p-j)};
    }
    bool lag(Pair z,int j) const {
        const auto& q=rule[j];
        if (wt(q.same_x|(z.f^op.rotate(z.f,j)))+wt(q.same_y|(z.g^op.rotate(z.g,j)))!=4*h)
            return false;
        return wt(z.f&q.x1)+wt(z.g&q.y1)==wt(z.f&q.x2)+wt(z.g&q.y2);
    }
    bool direct(Pair z,int j) const {
        W c=op.all^a^z.f,d=op.all^b^z.g;
        auto hits=[&](W x,W y){return wt(op.rotate(x,j)&y);};
        if (hits(a,a)+hits(z.f,z.f)+hits(c,c)+hits(b,b)+hits(z.g,z.g)+hits(d,d)!=2*h-2)
            return false;
        return hits(a,z.f)+hits(z.f,c)+hits(c,a)+hits(b,z.g)+hits(z.g,d)+hits(d,b)==2*h;
    }
    void witness(Pair z) const {
        need(op.image(z.f)==z.g && !(z.f&a) && !(z.g&b),"witness masks");
        for (int j=1;j<p;++j) need(direct(z,j),"witness lag");
        std::cout<<"pair "<<a<<' '<<b<<' '<<z.f<<' '<<z.g<<'\n'<<std::flush;
        if (p>=53) throw std::runtime_error("witness, pause");
    }
    void report() const {
        std::cout<<"case "<<a<<' '<<b;
        for (int i=0;i<3+p/2;++i) std::cout<<' '<<cnt[i];
        std::cout<<'\n';
    }
    void solve() {
        std::array<W,60> pivot{};
        std::array<Pair,60> pre{};
        std::vector<Pair> kernel;
        for (W s=sites;s;s &= s-1) {
            int i=low(s);
            Pair z{bit(i),op.columns[i]};
            W v=(z.g&b)|bit(p);
            while (v) {
                int j=low(v);
                if (!pivot[j]) {
                    pivot[j]=v;
                    pre[j]=z;
                    break;
                }
                v ^= pivot[j];
                z.add(pre[j]);
            }
            if (!v) kernel.push_back(z);
        }
        Pair current;
        if (t%2) {
            if (!pivot[p]) {report();return;}
            current=pre[p];
        }
        cnt[0]=bit(int(kernel.size()));
        for (W i=0;i<cnt[0];++i) {
            if (i) current.add(kernel[low(i)]);
            if (wt(current.f)!=t) continue;
            ++cnt[1];
            if (wt(current.g)!=t) continue;
            ++cnt[2];
            int j=1;
            for (;j<=p/2 && lag(current,j);++j) ++cnt[2+j];
            if (j>p/2) witness(current);
        }
        report();
    }
    void join() {
        W rest=sites;
        auto half=[&](int n) {
            std::vector<Pair> table(bit(n));
            for (int j=0;j<n;++j) {
                int i=low(rest);
                rest &= rest-1;
                for (int q=0;q<(1<<j);++q) {
                    Pair z=table[q];
                    table[q+(1<<j)]={z.f|bit(i),z.g^op.columns[i]};
                }
            }
            return table;
        };
        auto left=half(h-1),right=half(h);
        need(!rest,"split");
        int lg=h-1;
        auto index=[&](W x){return int(((x&b)*W(0x9e3779b97f4a7c15ULL))>>(64-lg));};
        std::vector<int> head(bit(lg),-1),prev(left.size());
        for (int i=0;i<int(left.size());++i) {
            int j=index(left[i].g);
            prev[i]=head[j];
            head[j]=i;
        }
        for (Pair r:right) {
            for (int i=head[index(r.g)];i>=0;i=prev[i]) {
                Pair z=r;
                z.add(left[i]);
                if ((z.g&b) || wt(z.f)%2!=t%2) continue;
                ++cnt[0];
                if (wt(z.f)!=t) continue;
                ++cnt[1];
                if (wt(z.g)!=t) continue;
                ++cnt[2];
                int j=1;
                for (;j<=p/2 && direct(z,j);++j) ++cnt[2+j];
                if (j>p/2) witness(z);
            }
        }
        report();
    }
};
}

int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: solve|join PERIOD SUPPORT < MASKS");
        std::string mode=argv[1];
        need(mode=="solve" || mode=="join","mode");
        Operator op(std::stoi(argv[2]),std::stoull(argv[3]));
        W a;
        while (std::cin>>a) {
            Case row(op,a);
            if (mode=="solve") row.solve();
            else row.join();
        }
        need(std::cin.eof(),"input");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
