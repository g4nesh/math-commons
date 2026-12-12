// Within one row, F is E+1 with site zero replaced by v.
// Input contains certified coordinates scaled by 2^20 from majority-one.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask=std::uint64_t;
using I=std::int64_t;
constexpr int Q=1<<20, B=256, M=59, W=32, K=30;
struct Point {
    int x=0,y=0;
    Point& operator+=(Point b) { x+=b.x; y+=b.y; return *this; }
};
struct Half {
    Mask sites;
    std::int16_t x[K], y[K];
};
int n,h,m;
Point z[M],c[M],term[M][M];
int freq[M];
Mask grid[K][W*W];

static I minimum(int lo,int hi) {
    I t=std::max({lo,-hi,0});
    return t*t;
}
static void prepare() {
    for(int i=0;i<n;i++) {
        if(!(std::cin>>z[i].x>>z[i].y>>c[i].x>>c[i].y))
            throw std::runtime_error("coordinate input");
        for(int t:{z[i].x,z[i].y,c[i].x,c[i].y})
            if(t < -Q || t > Q)throw std::runtime_error("coordinate range");
    }
    // Visit negative frequencies close to -2n/5 first.
    for(int j=0;j<m;j++)freq[j]=j+1;
    std::sort(freq,freq+m,[](int a,int b) {
        int da=std::abs(5*a-2*n), db=std::abs(5*b-2*n);
        return da==db?a<b:da<db;
    });
    for(int j=0;j<m;j++){ freq[m+j]=freq[j]; freq[j]=n-freq[j]; }
    for(int j=0;j<2*m;j++) {
        int k=freq[j];
        for(int i=0;i<n;i++) {
            term[j][i]=z[(k*i)%n];
            if(i!=n-1)term[j][i]+=c[(k*(i+1))%n];
        }
    }
    // Each cell covers every integer in the bin and both truncation
    // errors. Keep a site if its box can meet the closed power disk.
    int error=2*(Q/B)+2*h;
    for(int j=0;j<m;j++)for(int x=0;x<W;x++)for(int y=0;y<W;y++) {
        Mask sites=0;
        for(int v=1;v<n;v++) {
            Point p=c[(freq[j]*v)%n];
            int a=(x-W/2)*(Q/2)+p.x,b=(y-W/2)*(Q/2)+p.y;
            if(minimum(a-error,a+Q/2+error)+minimum(b-error,b+Q/2+error)
                  <=I(2*h)*Q*Q)sites|=Mask(1)<<v;
        }
        grid[j][x*W+y]=sites;
    }
}

static Point total(Mask sites,int j) {
    Point sum;
    while(sites) {
        sum+=term[j][__builtin_ctzll(sites)];
        sites&=sites-1;
    }
    return sum;
}
static void halves(std::vector<Half>& out,int i,int end,int size,Mask sites) {
    if(size<0 || 2*size>end-i+1)return;
    if(!size) {
        auto& t=out.emplace_back();
        t.sites=sites;
        for(int j=0;j<m;j++) {
            Point p=total(sites,j);
            t.x[j]=p.x/(Q/B);
            t.y[j]=p.y/(Q/B);
        }
        return;
    }
    for(int u=i;u+2*size<=end+1;u++)
        halves(out,u+2,end,size-1,sites|(Mask(1)<<u));
}

static Mask refine(Mask e,Mask sites) {
    for(int j=0;j<2*m && sites;j++) {
        Point b=total(e,j);
        for(Mask t=sites;t;t&=t-1) {
            int v=__builtin_ctzll(t);
            Point p=c[(freq[j]*v)%n];
            int x=b.x+p.x,y=b.y+p.y;
            if(minimum(x-2*h,x+2*h)+minimum(y-2*h,y+2*h)>I(2*h)*Q*Q)
                sites^=Mask(1)<<v;
        }
    }
    return sites;
}
static inline Mask coarse(const Half& a,const Half& b,Mask v) {
    for(int j=0;j<m;j++) {
        unsigned x=unsigned(a.x[j]+b.x[j]+8*B)/(B/2);
        unsigned y=unsigned(a.y[j]+b.y[j]+8*B)/(B/2);
        if((x|y)>=W)return 0;
        v&=grid[j][x*W+y];
        if(!v)return 0;
    }
    return v;
}

int main(int argc,char** argv) {
    if(argc!=6)return 1;
    n=std::stoi(argv[1]);
    int a=std::stoi(argv[2]),d=std::stoi(argv[3]);
    I begin=std::stoll(argv[4]),end=std::stoll(argv[5]);
    if(n<5 || n>M || n%6!=5 || (d!=0 && d!=1))return 2;
    h=(n+1)/3;
    m=(n-1)/2;
    if(a<d || a>=h)return 3;
    prepare();
    int left=(n-2)/2;
    std::vector<Half> l,r;
    halves(l,0,left-1-d,a-d,d?Mask(1)<<(left-1):0);
    halves(r,left+d,n-2,h-1-a,Mask(1)<<(n-1));
    if(begin<0 || end<=begin || end>I(l.size()))return 4;
    I count=0,choices=0,boxes=0,survivors=0;
    Mask all=(Mask(1)<<n)-1;
    for(I first=begin;first<end;first+=96) {
        for(I base=0;base<I(r.size());base+=128) {
            for(I i=first;i<std::min(first+96,end);i++) {
                const auto& u=l[i];
                for(I j=base;j<std::min(base+128,I(r.size()));j++) {
                    const auto& w=r[j];
                    Mask e=u.sites|w.sites;
                    Mask sites=all&~(1|e|(e<<1));
                    ++count;
                    choices+=__builtin_popcountll(sites);
                    Mask v=coarse(u,w,sites);
                    if(!v)continue;
                    boxes+=__builtin_popcountll(v);
                    v=refine(e,v);
                    if(v) {
                        survivors+=__builtin_popcountll(v);
                        std::cout<<"row "<<e<<" "<<v<<"\n";
                    }
                }
            }
        }
    }
    std::cout<<"complete "<<n<<" "<<a<<" "<<d<<" "<<begin<<" "<<end
             <<" "<<l.size()<<" "<<r.size()<<" "<<count<<" "<<choices
             <<" "<<boxes<<" "<<survivors<<"\n";
}
