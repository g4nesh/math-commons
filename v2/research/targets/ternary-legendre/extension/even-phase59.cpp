// All even windings at 59, common phase of order three modulo shifts.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
using U=std::uint64_t;
using I=std::int64_t;
constexpr U J=(U(1)<<59)-1, Rho=420134283961986372;
constexpr unsigned N=1u<<29;
using Wide=__int128;
constexpr I scale=I(1)<<36;
void need(bool x) { if(!x) throw std::runtime_error("even-phase59"); }
inline U rot(U x,int s) {return ((x<<s)&J)^(x>>(59-s));}

struct Pair {
    I x=0,y=0;
    Pair& operator+=(Pair v) { x+=v.x; y+=v.y; return *this; }
    Pair operator-(Pair v) const {return {x-v.x,y-v.y};}
};
Pair a[59][59],b[59][59];
U base[29];
I cap=120;
U count=0,reps=0,assignments=0,balanced=0,hits=0,rank[30]={},rejected[59]={};
U checksum=0;

void init() {
    Pair t[177];
    for(auto& v:t) need(bool(std::cin>>v.x>>v.y));
    for(int k=1;k<59;k++) for(int j=0;j<59;j++) {
        int z=(3*j*k)%177;
        a[k][j]=t[z]-t[(z+118)%177];
        b[k][j]=t[(z+59)%177]-t[(z+118)%177];
    }
    int pos=1;
    for(int i=0;i<29;i++,pos=4*pos%59)
        base[i]=rot(Rho,pos)^rot(Rho,59-pos);
    need(pos==1);
}

inline Pair wave(Pair* w,U x) {
    Pair v;
    for(;x;x&=x-1) v+=w[__builtin_ctzll(x)];
    return v;
}

void search(U A) {
    reps++;
    Pair row[59];
    for(int k=1;k<59;k++) row[k]=wave(a[k],A);
    U forbidden=A|(U(1)<<__builtin_ctzll(J^A));
    U piv[59]={},ker[29];
    int dim=0;
    for(auto x:base) {
        while(x&forbidden) {
            int r=__builtin_ctzll(x&forbidden);
            if(!piv[r]) {piv[r]=x; x=0; break;}
            x^=piv[r];
        }
        if(x) ker[dim++]=x;
    }
    rank[dim]++;
    assignments+=U(1)<<dim;
    U B=0;
    for(unsigned j=1;j<(1u<<dim);j++) {
        B^=ker[__builtin_ctz(j)];
        if(__builtin_popcountll(B)!=20) continue;
        need(!(B&forbidden));
        balanced++;
        checksum+=A*(B+1);
        int k;
        for(k=1;k<59;k++) {
            Pair z=row[k];
            z+=wave(b[k],B);
            Wide norm=Wide(z.x)*z.x+Wide(z.y)*z.y;
            if(norm>Wide(cap)*scale*scale+2*78*12*scale+78*78) break;
        }
        if(k<59) {rejected[k]++;continue;}
        hits++;
        std::cout<<"H "<<A<<" "<<B<<"\n";
    }
}

bool least(unsigned v) {
    unsigned x=v;
    for(int i=1;i<29;i++) {
        x=(x>>1)|((x&1)<<28);
        if(x<v) return false;
    }
    return true;
}

int main(int argc,char** argv) {
    if(argc==2) cap=std::stoi(argv[1]);
    need(argc<=2 && 120<=cap && cap<=144);
    init();
    U A=J;
    for(unsigned i=1;i<N;i++) {
        A^=base[__builtin_ctz(i)];
        if(__builtin_popcountll(A)!=19) continue;
        count++;
        unsigned t=i^(i>>1);
        if(least(t)) search(A);
    }
    need(count==29*reps);
    std::cout<<"D";
    for(auto x:rank) std::cout<<' '<<x;
    std::cout<<"\nR";
    for(auto x:rejected) std::cout<<' '<<x;
    std::cout<<"\nS "<<count<<" "<<reps<<" "<<assignments<<" "<<balanced<<" "<<hits<<" "<<checksum<<"\n";
}
