// Swap two letters after translating a row. Project disjointness and
// the parity test onto the union of the marked masks before lifting.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using W=std::uint64_t;
using Count=std::array<W,8>;
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
W bit(int i) {return W(1)<<i;}
void need(bool ok,const char* msg) {if(!ok)throw std::runtime_error(msg);}

struct Basis {
    int rank=0,nullity=0;
    W pivot[8],value[8],source[8],kernel[8];
    void reduce(W& x,W& t) const {
        for(int i=0;i<rank;++i) {
            W take=W(0)-W(bool(x&pivot[i]));
            x^=take&value[i];
            t^=take&source[i];
        }
    }
    void insert(W x,W t) {
        reduce(x,t);
        if(x) {
            pivot[rank]=x&-x;
            value[rank]=x;
            source[rank++]=t;
        } else kernel[nullity++]=t;
    }
};

struct Entry { W mask,image; };
struct Search {
    int p,h,width,rmax;
    W v,all,m,inverse[59];
    W deficient=0;
    Count stats[3]{};
    std::vector<Entry> suffix[59];
    int length[59][60]{};

    W shift(W x,int j) const {return ((x<<j)&all)|(x>>(p-j));}
    W product(W x,W y) const {
        W z=0;
        for(;x;x&=x-1)z^=shift(y,low(x));
        return z;
    }
    W apply(W x) const {
        W z=0;
        for(;x;x&=x-1)z^=inverse[low(x)];
        return z;
    }
    Search(int n,W u,W mask,int w):p(n),h((n+1)/3),width(w),v(u),m(mask) {
        need(p==5||p==11||p==53||p==59,"period");
        need(w>0 && w<=8 && !(w%2) && w<p,"width");
        rmax=std::min({2,p-w,8-w});
        all=bit(p)-1;
        need(v && v<=all && (p<53 || wt(v)==13),"quotient");
        for(int i=0;i<p;i++) {
            need((wt(v&shift(v,i))&1)==(i==0),"unitarity");
            inverse[i]=shift(m,i);
        }
        need(m<=all && !(wt(m)%2) && (m^product(m,v))==(all^1),"inverse");
    }

    void lift(W e,W b,W delta,int size,int r) {
        Count& c=stats[r];
        W f=apply(delta)^((size&1)?all:0),g=f^delta;
        need(!(delta&~all) && !(wt(delta)%2) && !(e&f) && !(b&g),"lift");
        ++c[4];
        if(wt(f)!=size || wt(g)!=size)return;
        ++c[5];
        W second=all^b^g;
        need(product(v,e)==b && product(v,f)==g && wt((e^b)|(f^second))==width+r,"images");
        std::cout<<"word "<<width+r<<" "<<e<<" "<<f<<" "<<b<<" "<<second<<"\n";
        for(int i=1;i<=p/2;i++)
            if(wt(shift(e,i)&f)+wt(shift(b,i)&g)!=wt(shift(f,i)&e)+wt(shift(g,i)&b))
                return;
        ++c[6];
        for(int i=1;i<=p/2;i++) {
            int same=0;
            for(W x:{e,f,all^e^f,b,g,second})same+=wt(x&shift(x,i));
            if(same!=2*h-2)return;
        }
        ++c[7];
        std::cout<<"pair "<<width+r<<" "<<e<<" "<<f<<" "<<b<<" "<<second<<std::endl;
        need(p<53,"physical witness");
    }

    void mark(W e,W d) {
        W b=e^d,inside=e|b,outside=all^inside;
        int k=wt(e),size=2*h-1-k;
        deficient+=k==h-1;
        W seed=apply(inside)^((size&1)?all:0); // M annihilates the all-ones word.
        Basis system;
        for(W x=d;x;x&=x-1) {
            int j=low(x);
            system.insert((inverse[j]&inside)^(bit(j)&b)^bit(p),bit(j));
        }
        auto solve=[&](W extra,W image,int r) {
            W base=outside^extra;
            W target=((seed^image)&inside)^(W(wt(base)%2)<<p);
            W t=0;
            system.reduce(target,t);
            if(target)return;
            for(int i=0;i<(1<<system.nullity);i++) {
                if(i)t^=system.kernel[low(i)]; // Gray order
                lift(e,b,base^t,size,r);
            }
        };
        solve(0,0,0);
        if(!rmax)return;
        for(W x=outside;x;x&=x-1) {
            int i=low(x);
            solve(bit(i),inverse[i],1);
            if(rmax==2)for(W y=x&(x-1);y;y&=y-1) {
                int j=low(y);
                solve(bit(i)|bit(j),inverse[i]^inverse[j],2);
            }
        }
    }

    // Store suffixes by residue and decreasing least site.
    void right(int i,int left,int sum,W d,W a) {
        if(!left) {
            suffix[(p-sum%p)%p].push_back({d,a});
            return;
        }
        for(int j=i;j<=p-left;j++)
            right(j+1,left-1,sum+j,d|bit(j),a^inverse[j]);
    }
    void first(int i,int left,int sum,W d,W a) {
        if(left) {
            for(int j=i;j<=p-width/2-left;j++)
                first(j+1,left-1,sum+j,d|bit(j),a^inverse[j]);
            return;
        }
        auto key=sum%p;
        auto list=suffix[key].data();
        int end=length[key][i];
        stats[0][0]+=end;
        for(int j=0;j<end;j++) {
            W e=a^list[j].image;
            int weight=wt(e);
            if(weight==2*h)e^=all;
            else if(weight!=h)continue;
            W delta=d|list[j].mask;
            if(wt(e&delta)!=width/2)continue;
            ++stats[0][1];
            mark(e,delta);
        }
    }
    void run() {
        for(int j=p-width/2;j>=width/2;j--) {
            right(j+1,width/2-1,j,bit(j),inverse[j]);
            for(int i=0;i<p;i++)length[i][j]=int(suffix[i].size());
        }
        first(0,width/2,0,0,0);
        for(int r=0;r<=rmax;r++) {
            auto& c=stats[r];
            c[0]=stats[0][0]; c[1]=stats[0][1];
            auto subsets=[&](W n)->W {
                if(!r)return 1;
                if(r==1)return n;
                return n*(n-1)/2;
            };
            int n=p-h-width/2;
            c[2]=((c[1]-deficient)*subsets(n)+deficient*subsets(n+1))<<width;
            c[3]=c[2]/2;
            std::cout<<"done "<<p<<" "<<v<<" "<<width<<" "<<r<<" "<<deficient;
            for(auto x:c)std::cout<<" "<<x;
            std::cout<<"\n";
        }
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==5,"provide period, shifted quotient, inverse and width");
        Search(std::stoi(argv[1]),std::stoull(argv[2]),std::stoull(argv[3]),std::stoi(argv[4])).run();
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
