// Fixed signed agreements. Enumerate the quadratic skew equations on all shared masks.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef __AVX512F__
#include <immintrin.h>
#endif

namespace {
using U=std::uint64_t;
using V=std::uint32_t;
using Row=std::array<U,7>;
int low(U x){return __builtin_ctzll(x);}
int wt(U x){return __builtin_popcountll(x);}
U bit(int j){return U(1)<<j;}
void need(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}

struct System {
    U lhs[60]{};
    int rhs[60]{};
    bool insert(U mask,int value) {
        while(mask){
            int k=low(mask);
            if(!lhs[k]){
                lhs[k]=mask;
                rhs[k]=value;
                return true;
            }
            mask^=lhs[k];
            value^=rhs[k];
        }
        return value==0;
    }
    U complete(U x,int n) const {
        for(int j=n-1;j>=0;--j)
            if(lhs[j] && (__builtin_parityll(lhs[j]&x)^rhs[j]))x|=bit(j);
        return x;
    }
};

struct Search {
    int p,h,n,dim=0;
    U full,b,minus,basis[32]{},hits=0,check_xor=0,check_sum=0;
    V linear[32]{},cross[32][32]{};
    Row stats[2]{};
    Search(int length,U pos,U neg):p(length),h((p+1)/3),n(p/2),full(bit(p)-1),b(pos|neg),minus(neg) {
        need((wt(b)==6 || wt(b)==8) && wt(pos)==wt(neg) && !(pos&neg) && b<=full,"blocks");
        int sum=0;
        for(int j=0;j<p;j++)sum+=j*(int(pos>>j&1)-int(neg>>j&1));
        need(sum%p==0,"unequal sums");
    }
    U rot(U x,int j) const {
        return ((x<<j)&full)|(x>>(p-j));
    }
    int corr(U a,U neg,int j) const {
        U pos=a^neg;
        return wt(rot(a,j)&a)-2*(wt(rot(pos,j)&neg)+wt(rot(neg,j)&pos));
    }
    int skew(U e,U a,U neg,int j) const {
        auto cross=[&](int r){return wt(rot(e,r)&a)-2*wt(rot(e,r)&neg);};
        return cross(j)-cross(p-j);
    }
    bool physical(U e,U x,U y) const {
        for(int j=1;j<p;j++){
            int count[3]{};
            for(U f:{x,y}){
                U a[3]={e,f,full^e^f};
                for(int d=0;d<3;d++)for(int i=0;i<3;i++)
                    count[d]+=wt(rot(a[i],j)&a[(i+d)%3]);
            }
            if(count[0]!=2*h-2 || count[1]!=2*h || count[2]!=2*h)return false;
        }
        return true;
    }
    void finish(U e,int size) {
        U neg=minus;
        Row& r=stats[size-h+1];
        ++r[0];
        U large=full^b^e;
        // The test leading here uses only the second bit of the skew.
        for(int j=1;j<=n;++j){
            int k=skew(e,b,neg,j);
            if(k)return;
        }
        ++r[1];
        System sys;
        // At odd large size impose sum +1. At even size impose first sign +.
        int weight=wt(large)/2;
        if(!(wt(large)&1))need(sys.insert(large&-large,0),"first sign");
        need(sys.insert(large,weight&1),"large orientation");
        int goal=2*size-h-1;
        for(int j=1;j<=n;j++){
            int a=3*wt(e&rot(e,j))+corr(b,neg,j)+wt(large&rot(large,j))-goal;
            if(a%2 || !sys.insert(large&(rot(large,j)^rot(large,p-j)),(a/2)&1))return;
        }
        ++r[2];
        U free=large;
        for(int j=0;j<p;j++)if(sys.lhs[j])free^=bit(j);
        for(U y=free;;y=(y-1)&free){
            U q=sys.complete(y,p);
            ++r[3];
            if(wt(q)==weight){
                ++r[4];
                bool ok=true;
                for(int j=1;j<=n && ok;j++){
                    ok=3*wt(e&rot(e,j))+corr(b,neg,j)+corr(large,q,j)==goal;
                }
                if(ok){
                    ++r[5];
                    U x=(b^neg)|(large^q);
                    U z=(b^neg)|q;
                    need(physical(e,x,z),"directed differences");
                    ++r[6];
                    std::cout<<"pair "<<p<<" "<<e<<" "<<x<<" "<<z<<std::endl;
                    need(p<53,"physical witness");
                }
            }
            if(!y)break;
        }
    }
    U build(U x) const {
        U out=0;
        for(;x;x&=x-1)out^=basis[low(x)];
        return out;
    }
    bool test(U e) const {
        for(int j=1;j<=n;j++)if(skew(e,b,minus,j)%4)return false;
        return true;
    }
    void record(U e) {
        need(!(e&b) && test(e),"bad quadratic solution");
        hits++;
        check_xor^=e;
        check_sum+=e;
        int size=wt(e);
        if(size==h || size==h-1)finish(e,size);
    }
    void equations(){
        System phase;
        for(int j=1;j<=n;j++)need(phase.insert(rot(b,j)^rot(b,p-j),0),"binary phase");
        for(U x=b;x;x&=x-1)need(phase.insert(x&-x,0),"forbidden site");
        for(int i=0;i<p;i++)if(!phase.lhs[i]){
            need(dim<30,"dimension");
            basis[dim++]=phase.complete(bit(i),p);
        }
        for(int i=0;i<dim;i++){
            for(int j=1;j<=n;j++){
                int a=skew(basis[i],b,minus,j);
                need(a%2==0,"kernel");
                linear[i]|=V((a/2)&1)<<(j-1);
            }
            for(int t=0;t<i;t++){
                U both=basis[i]&basis[t];
                for(int j=1;j<=n;j++)
                    cross[i][t]|=V(__builtin_parityll(both&(rot(b,j)^rot(b,p-j))))<<(j-1);
            }
        }
    }
    V value(U x) const {
        V v=0;
        while(x){
            int t=low(x);
            v^=linear[t];
            x&=x-1;
            for(U y=x;y;y&=y-1)v^=cross[low(y)][t];
        }
        return v;
    }
    void scalar(bool direct){
        U e=0;
        for(U i=0;i<bit(dim);i++){
            if(i)e^=basis[low(i)];
            if(direct?test(e):value(i^(i>>1))==0)record(e);
        }
    }
#ifdef __AVX512F__
    // Keep the last six variables in 64 parallel evaluations. Traverse the others
    // in reflected Gray order. At a flip t only bit t-1 of the lower prefix is set.
    void parallel(){
        constexpr int lanes=4;
        const int d=dim-6;
        __m512i state[lanes],shift[32][lanes];
        V diff[32]{};
        alignas(64) V row[16];
        for(int k=0;k<lanes;k++){
            for(int j=0;j<16;j++)row[j]=value(U(16*k+j)<<d);
            state[k]=_mm512_load_si512(row);
            for(int t=0;t<d;t++){
                for(int j=0;j<16;j++){
                    V x=0;
                    for(U y=16*k+j;y;y&=y-1)x^=cross[d+low(y)][t];
                    row[j]=x;
                }
                shift[t][k]=_mm512_load_si512(row);
            }
        }
        for(int t=0;t<d;t++)diff[t]=linear[t]^(t?cross[t][t-1]:0);
        for(U i=0;i<bit(d);i++){
            if(i){
                int t=low(i);
                __m512i base=_mm512_set1_epi32(diff[t]);
                for(int k=0;k<lanes;k++)
                    state[k]=_mm512_ternarylogic_epi32(state[k],base,shift[t][k],0x96);
                for(int j=0;j<t;j++)diff[j]^=cross[t][j];
            }
            U ok=0;
            for(int k=0;k<lanes;k++)
                ok|=U(_mm512_cmpeq_epi32_mask(state[k],_mm512_setzero_si512()))<<(16*k);
            for(;ok;ok&=ok-1)record(build((i^(i>>1))|(U(low(ok))<<d)));
        }
    }
#endif
    void run(bool direct){
        equations();
#ifdef __AVX512F__
        if(!direct && dim>=6)parallel();else
#endif
        scalar(direct);
        need(hits,"zero was lost");
        std::cout<<"done "<<p<<" "<<(b^minus)<<" "<<minus<<" "<<dim<<" "<<hits<<" "<<check_xor<<" "<<check_sum;
        for(auto& a:stats)for(U v:a)std::cout<<" "<<v;
        std::cout<<"\n";
    }
};
}

int main(int argc,char**argv){
    try{
        need(argc>=4 && argc%2==0,"PERIOD POS NEG ...");
        int a=std::stoi(argv[1]),p=a<0?-a:a;
        need(p==11 || p==29 || p==53 || p==59,"period");
        for(int i=2;i<argc;i+=2)
            Search(p,std::stoull(argv[i]),std::stoull(argv[i+1])).run(a<0);
    }catch(const std::exception& e){
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
