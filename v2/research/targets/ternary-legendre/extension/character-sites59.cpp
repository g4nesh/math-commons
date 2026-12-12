// Direct enumeration of supports of unit deviations for the character case at 59.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <stdexcept>
using I=std::int64_t;
using M=std::uint32_t;
using Wide=__int128_t;
using Wave=__m512i;
constexpr I S=I(1)<<36,G=512;
constexpr M all=(M(1)<<29)-1;
I grid[59],countP,countPN,coarse,fine;
M bit[29],p;
int site[29],h;
Wave column[29],rest[29],cap;
void need(bool ok){if(!ok)throw std::runtime_error("character supports");}
void exact(M n){
    coarse++;
    need(!(p&n) && __builtin_popcount(p)==h && __builtin_popcount(n)==h);
    I peak=0;
    for(int k=1;k<=29;k++){
        I x=0;
        for(M m=p;m;m&=m-1)x+=grid[site[__builtin_ctz(m)]*k%59];
        for(M m=n;m;m&=m-1)x-=grid[site[__builtin_ctz(m)]*k%59];
        peak=std::max(peak,std::abs(x));
    }
    need(peak<7*S);
    Wide y=20*S-peak,r=Wide(177)*S*S;
    if((y+2*h)*(y+2*h)<r)return;
    need((y-2*h)*(y-2*h)>r);
    fine++;
    std::cout<<"H "<<h<<" "<<p<<" "<<n<<"\n";
}
template<int R>
void negatives(int start,M n,Wave w){
    for(int j=start;j<=29-h-R;j++){
        Wave v=_mm512_sub_epi16(w,rest[j]);
        if constexpr(R>1){
            negatives<R-1>(j+1,n|bit[j],v);
        }else{
            ++countPN;
            if(!_mm512_cmpgt_epi16_mask(_mm512_abs_epi16(v),cap))exact(n|bit[j]);
        }
    }
}
M rotate(M m,int j){return ((m>>j)|(m<<(29-j)))&all;}
template<int H>
void search(){
    h=H;
    countP=countPN=coarse=fine=0;
    cap=_mm512_set1_epi16(6696*G/1000+h);
    // Gosper's successor for the remaining h-1 positions.
    for(M m=(1U<<(H-1))-1;m<1U<<28;){
        p=(m<<1)|1;
        M b=m&-m,r=m+b;
        m=r|(((m^r)/b)>>2);
        bool first=true;
        for(int j=1;j<29;j++)if(rotate(p,j)<p){first=false;break;}
        if(!first)continue;
        ++countP;
        Wave v=_mm512_setzero_si512();
        int t=0;
        for(int i=0;i<29;i++){
            if((p>>i)&1)v=_mm512_add_epi16(v,column[i]);
            else{rest[t]=column[i];bit[t++]=1U<<i;}
        }
        need(t==29-h);
        negatives<H>(0,0,v);
    }
    need(fine%2==0);
    std::cout<<"S "<<h<<" "<<countP<<" "<<countPN<<" "<<coarse<<" "<<fine<<std::endl;
}
int main(int argc,char**argv){
    need(argc==3);
    int low=std::stoi(argv[1]),high=std::stoi(argv[2]);
    need(2<=low && low<=high && high<=8);
    for(auto& g:grid)need(bool(std::cin>>g)&&-2*S<=g&&g<=2*S);
    for(int i=0,t=1;i<29;i++,t=2*t%59){
        site[i]=t;
        std::int16_t row[32]={};
        for(int j=1;j<=29;j++){
            I x=G*grid[t*j%59];
            I y=(x<0?-1:1)*((std::abs(x)+S/2)/S);
            need(2*std::abs(x-y*S)+2*G<S);
            row[j-1]=y;
        }
        column[i]=_mm512_loadu_si512(row);
    }
    for(int j=low;j<=high;j++)switch(j){
        case 2:search<2>();break;
        case 3:search<3>();break;
        case 4:search<4>();break;
        case 5:search<5>();break;
        case 6:search<6>();break;
        case 7:search<7>();break;
        case 8:search<8>();break;
    }
}
