// Alphabet rotation after reversal, at a specified distance up to eight.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using W=std::uint64_t;
W bit(int j) {return W(1)<<j;}
int wt(W x) {return __builtin_popcountll(x);}
int low(W x) {return __builtin_ctzll(x);}
void need(bool ok,const char* reason) {if(!ok)throw std::runtime_error(reason);}
using Labels=std::array<unsigned char,8>;
using Table=std::array<W,26>; // ceil(1640/64)
using Stats=std::array<W,7>;

struct Search {
    int p,h,d,blocks;
    W u,all;
    Stats counts{};
    W col[59]{};
    int pos[8]{};
    Table allowed[9][256]{};
    std::vector<Labels> labels;
    W shift(W a,int t) const {return ((a<<t)&all)|(a>>(p-t));}

    Search(int n,W mask,int distance):p(n),h((p+1)/3),d(distance),u(mask) {
        need(p==5||p==11||p==53||p==59,"period");
        need(1<=d && d<=8 && d<=p,"distance");
        all=bit(p)-1;
        need(u && u<=all && (p<53||wt(u)==13),"operator");
        for(int j=0;j<p;j++) {
            need(wt(shift(u,j)&u)%2==(j==0),"unitarity");
            for(W a=shift(u,j);a;a&=a-1)col[j]|=bit((p-low(a))%p);
        }
        build(0,0,Labels{});
        blocks=(labels.size()+63)/64;
        need(blocks>0 && blocks<=26,"label count");
        for(unsigned i=0;i<labels.size();i++) {
            int value[256]={};
            for(int s=0;s<(1<<d);s++) {
                if(s)value[s]=value[s&(s-1)]^labels[i][low(s)];
                if(value[s])allowed[8][s][i/64]|=bit(i%64);
                for(int j=0;j<d;j++)
                    if(!value[s] || value[s]==labels[i][j])allowed[j][s][i/64]|=bit(i%64);
            }
        }
    }

    void build(int i,int x,Labels l) {
        if(i==d) {
            if(x==3)labels.push_back(l);
            return;
        }
        for(int t=1;t<=3;t++) {
            l[i]=t;
            build(i+1,x^t,l);
        }
    }

    void inspect(int index) {
        W a=0,b=0,c=0,f=0;
        for(int j=0;j<d;j++) {
            int t=labels[index][j];
            if(t&1) {a|=bit(pos[j]); c^=col[pos[j]];}
            if(t&2) {b|=bit(pos[j]); f^=col[pos[j]];}
        }
        W x=c^a^b,y=f^a,k=x^a,q=y^b;
        need((x|y)==all && (k|q)==all,"nonzero filter");
        ++counts[3];
        if(wt(y)!=2*h || wt(x)!=2*h-1 || wt(k)!=2*h || wt(q)!=2*h-1)return;
        W e=all^y,r=all^x,s=all^q,g=all^k;
        ++counts[4];
        std::cout<<"word "<<e<<" "<<r<<" "<<s<<" "<<g<<"\n";
        for(int i=1;i<=p/2;i++)
            if(wt(shift(e,i)&r)+wt(shift(g,i)&s)!=wt(shift(r,i)&e)+wt(shift(s,i)&g))return;
        ++counts[5];
        for(int i=1;i<=p/2;i++) {
            int matches=0;
            for(W t:{e,r,all^e^r,s,g,all^s^g})matches+=wt(shift(t,i)&t);
            if(matches!=2*h-2)return;
        }
        ++counts[6];
        std::cout<<"pair "<<e<<" "<<r<<" "<<s<<" "<<g<<std::endl;
        need(p<53,"physical witness");
    }

    void cover() {
        ++counts[1];
        counts[2]+=labels.size();
        unsigned char incidence[59]={};
        W outside=all;
        for(int j=0;j<d;j++) {
            outside^=bit(pos[j]);
            for(W v=col[pos[j]];v;v&=v-1)incidence[low(v)]|=1<<j;
        }
        // First demand that the two words are nonzero on the support.
        Table pass=allowed[0][incidence[pos[0]]];
        for(int j=1;j<d;j++) {
            const Table& row=allowed[j][incidence[pos[j]]];
            for(int k=0;k<blocks;k++)pass[k]&=row[k];
        }
        // Outside the support, singleton contributions are always nonzero.
        for(W t=outside;t;t&=t-1) {
            int s=incidence[low(t)];
            if(!(s&(s-1)))continue;
            const Table& row=allowed[8][s];
            W any=0;
            for(int k=0;k<blocks;k++)any|=(pass[k]&=row[k]);
            if(!any)return;
        }
        for(int k=0;k<blocks;k++)
            for(W m=pass[k];m;m&=m-1)inspect(64*k+low(m));
    }

    void supports(int start,int size,W covered) {
        if(size==d-1) {
            counts[0]+=p-start;
            for(int i=start;i<p;i++)
                if((covered|bit(i)|col[i])==all) {
                    pos[size]=i;
                    cover();
                }
            return;
        }
        for(int i=start;i<=p-d+size;i++) {
            pos[size]=i;
            supports(i+1,size+1,covered|bit(i)|col[i]);
        }
    }

    void run() {
        supports(0,0,0);
        std::cout<<"done "<<p<<" "<<u<<" "<<d;
        for(auto n:counts)std::cout<<" "<<n;
        std::cout<<"\n";
    }
};

int main(int argc,char** argv) {
    try {
        need(argc==4,"provide period, quotient and distance");
        Search(std::stoi(argv[1]),std::stoull(argv[2]),std::stoi(argv[3])).run();
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
