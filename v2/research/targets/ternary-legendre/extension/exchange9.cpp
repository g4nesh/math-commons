// Test an exact distance, reducing each available outside column once.
#include "exchange8-base.hpp"

namespace {
struct Column {
    W sites,residue,part;
    Column operator+(Column b) const {
        return {sites^b.sites,residue^b.residue,part^b.part};
    }
};

struct Exact : Search {
    int extra;
    Count tally{};
    Exact(int p,W u,W m,int w,int r):Search(p,u,m,w),extra(r) {
        need(0<=r && r<=3 && r+w<=9 && r+w<=p,"distance");
    }
    void candidate(W e,W b,W delta,int size) {
        W f=apply(delta)^((size&1)?all:0),g=f^delta;
        need(!(wt(delta)%2) && !(e&f) && !(b&g),"disjointness");
        ++tally[4];
        if(wt(f)!=size || wt(g)!=size)return;
        ++tally[5];
        W t=all^b^g;
        need(product(v,e)==b && product(v,f)==g && wt((e^b)|(f^t))==width+extra,"image");
        std::cout<<"word "<<e<<" "<<f<<" "<<b<<" "<<t<<"\n";
        for(int j=1;j<=p/2;++j)
            if(wt(shift(e,j)&f)+wt(shift(b,j)&g)!=wt(shift(f,j)&e)+wt(shift(g,j)&b))
                return;
        ++tally[6];
        for(int j=1;j<=p/2;++j) {
            int matches=0;
            for(W mask:{e,f,all^e^f,b,g,t})matches+=wt(shift(mask,j)&mask);
            if(matches!=2*h-2)return;
        }
        ++tally[7];
        std::cout<<"pair "<<e<<" "<<f<<" "<<b<<" "<<t<<std::endl;
        need(p<53,"physical witness");
    }
    void mark_exact(W e,W d) {
        W b=e^d,inside=e|b,outside=all^inside;
        int k=wt(e),size=2*h-1-k;
        ++tally[1];
        deficient+=k==h-1;
        Basis system;
        for(W x=d;x;x&=x-1) {
            int j=low(x);
            system.insert((inverse[j]&inside)^(bit(j)&b)^bit(p),bit(j));
        }
        auto column=[&](W sites,W image) {
            W u=(image&inside)^(W(wt(sites)&1)<<p),t=0;
            system.reduce(u,t);
            return Column{sites,u,t};
        };
        auto solve=[&](Column z) {
            if(z.residue)return;
            W delta=z.sites^z.part;
            for(int j=0;j<(1<<system.nullity);++j) {
                if(j)delta^=system.kernel[low(j)];
                candidate(e,b,delta,size);
            }
        };
        Column base=column(outside,apply(inside)^((size&1)?all:0));
        if(!extra){solve(base);return;}
        Column terms[59];
        int n=0;
        for(W x=outside;x;x&=x-1) {
            int i=low(x);
            Column y=column(bit(i),inverse[i]);
            if(extra==1)solve(base+y);
            else terms[n++]=y;
        }
        for(int i=0;i<n;++i)for(int j=0;j<i;++j) {
            Column pair=base+terms[i]+terms[j];
            if(extra==2)solve(pair);
            else for(int k=0;k<j;++k)
                if(pair.residue==terms[k].residue)solve(pair+terms[k]);
        }
    }
    void prefix(int pos,int left,int sum,W d,W a) {
        if(left) {
            for(int j=pos;j<=p-width/2-left;++j)
                prefix(j+1,left-1,sum+j,d|bit(j),a^inverse[j]);
            return;
        }
        int key=sum%p,end=length[key][pos];
        tally[0]+=end;
        for(int j=0;j<end;++j) {
            const auto& item=suffix[key][j];
            W e=a^item.image;
            int k=wt(e);
            if(k==2*h)e^=all;
            else if(k!=h)continue;
            W delta=d|item.mask;
            if(wt(e&delta)==width/2)mark_exact(e,delta);
        }
    }
    void run_exact() {
        for(int j=p-width/2;j>=width/2;--j) {
            right(j+1,width/2-1,j,bit(j),inverse[j]);
            for(int k=0;k<p;++k)length[k][j]=int(suffix[k].size());
        }
        prefix(0,width/2,0,0,0);
        auto subsets=[&](int n) {
            W total=1;
            for(int j=0;j<extra;++j)total=total*(n-j)/(j+1);
            return total;
        };
        int n=p-h-width/2;
        tally[2]=((tally[1]-deficient)*subsets(n)+deficient*subsets(n+1))<<width;
        tally[3]=tally[2]/2;
        std::cout<<"done "<<p<<" "<<v<<" "<<width<<" "<<extra<<" "<<deficient;
        for(W x:tally)std::cout<<" "<<x;
        std::cout<<"\n";
    }
};
}
int main(int argc,char** argv) {
    try {
        need(argc==6,"PERIOD OPERATOR INVERSE WIDTH EXTRA");
        Exact(std::stoi(argv[1]),std::stoull(argv[2]),std::stoull(argv[3]),
              std::stoi(argv[4]),std::stoi(argv[5])).run_exact();
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
