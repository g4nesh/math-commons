// Centered masks A with B=H*A disjoint and of the same weight.
// Two independent choices of the marked coset and the partition of remaining sites.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __AVX512F__
#include <immintrin.h>
#endif

namespace {
using U=std::uint64_t;
U bit(int i){return U(1)<<i;}
int low(U x){return __builtin_ctzll(x);}
int wt(U x){return __builtin_popcountll(x);}
void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}

struct Entry {U a=0,b=0;int sum=0;};
struct Bucket {std::vector<U> a,b;};
struct Search {
    int p,h,mode,tail;
    U all,H=0,marked,heads=0,visits=0,disjoint=0,balanced=0;
    U overlap[20]{},output[20]{},cases[20]{};
    std::vector<int> units,L,R;
    std::vector<Bucket> bins;
    U rot(U x,int j) const {return ((x<<j)&all)|(x>>(p-j));}
    U image(U a) const {
        U r=0;
        for(;a;a&=a-1)r^=rot(H,low(a));
        return r;
    }
    U dilate(U a,int u) const {
        U r=0;
        for(;a;a&=a-1)r|=bit(u*low(a)%p);
        return r;
    }
    bool least(U a) const {
        for(int u:units)if(dilate(a,u)<a)return false;
        return true;
    }
    Search(int length,int second):p(length),h((p+1)/3),mode(second),
        tail(p==53?22:p==29?12:3),all(bit(p)-1),bins(p*(h+1)) {
        for(int i=1;i<p;i++)H|=bit(i*i*i*i%p);
        for(U x=H;x;x&=x-1)units.push_back(low(x));
        marked=dilate(H,mode?2:1);
        for(int k=0;k<p;k++){
            int i=mode?p-1-k:k;
            if(!(marked&bit(i)))L.push_back(i);
        }
        R.assign(L.end()-tail,L.end());
        L.resize(L.size()-tail);
        need(wt(marked)+int(L.size()+R.size())==p,"partition");
    }
    template<typename Visitor>void subsets(const std::vector<int>& sites,Visitor f) const {
        Entry x;
        for(U i=0;i<bit(sites.size());i++){
            if(i){
                int j=sites[low(i)];
                x.a^=bit(j);
                x.b^=rot(H,j);
                x.sum+=(x.a&bit(j))?j:-j;
            }
            f(x);
        }
    }
    void accept(U a,U b,int tag){
        ++disjoint;
        ++overlap[tag];
        need(!(a&b),"intersection");
        if(wt(b)!=h)return;
        int sum=0;
        for(U x=a;x;x&=x-1)sum+=low(x);
        need(wt(a)==h && sum%p==0 && image(a)==b && least(a&marked),"join");
        ++balanced;
        ++output[tag];
        std::cout<<"row "<<a<<" "<<b<<"\n";
    }
    void join(U a,U b,int tag,const Bucket& bin){
        size_t count=bin.a.size();
        cases[tag]+=count;
        visits+=count;
        size_t j=0;
#ifdef __AVX512F__
        __m512i va=_mm512_set1_epi64(a),vb=_mm512_set1_epi64(b);
        for(;j+8<=count;j+=8){
            __m512i x=_mm512_or_si512(va,_mm512_loadu_si512(bin.a.data()+j));
            __m512i y=_mm512_xor_si512(vb,_mm512_loadu_si512(bin.b.data()+j));
            unsigned m=_mm512_testn_epi64_mask(x,y);
            while(m){
                size_t i=j+low(m);
                accept(a|bin.a[i],b^bin.b[i],tag);
                m&=m-1;
            }
        }
#endif
        for(;j<count;j++){
            U x=a|bin.a[j],y=b^bin.b[j];
            if(!(x&y))accept(x,y,tag);
        }
    }
    void run(){
        subsets(R,[&](Entry x){
            if(wt(x.a)>h)return;
            auto& t=bins[wt(x.a)*p+x.sum%p];
            t.a.push_back(x.a);
            t.b.push_back(x.b);
        });
        std::vector<int> sites;
        for(U x=marked;x;x&=x-1)sites.push_back(low(x));
        subsets(sites,[&](Entry m){
            if(!least(m.a))return;
            heads++;
            int tag=wt(m.a);
            subsets(L,[&](Entry x){
                int weight=h-tag-wt(x.a);
                if(weight<0 || weight>tail)return;
                int t=(p-(m.sum+x.sum)%p)%p;
                join(m.a|x.a,m.b^x.b,tag,bins[weight*p+t]);
            });
        });
        for(int i=0;i<=wt(marked);i++)
            std::cout<<"block "<<i<<" "<<cases[i]<<" "<<overlap[i]<<" "<<output[i]<<"\n";
        std::cout<<"done "<<p<<" "<<mode<<" "<<H<<" "<<marked<<" "<<heads<<" "
                 <<visits<<" "<<disjoint<<" "<<balanced<<"\n";
    }
};
}

int main(int argc,char**argv){
    try{
        need(argc==3,"PERIOD SECOND");
        int p=std::stoi(argv[1]),mode=std::stoi(argv[2]);
        need((p==11 || p==29 || p==53) && (mode==0 || mode==1),"case");
        Search(p,mode).run();
    }catch(const std::exception& exc){
        std::cerr<<exc.what()<<"\n";
        return 1;
    }
}
