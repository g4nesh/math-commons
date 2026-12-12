// Enumerate the signs for equal numbers of unit deviations of each sign, entries 0, 1 and -1 at period 59.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <immintrin.h>
using I=std::int64_t;
using V=std::array<I,29>;
using Wide=__int128_t;
constexpr I S=I(1)<<36,C=6696,B=1000;
void need(bool b){if(!b)throw std::runtime_error("signs");}
I root(Wide n){
    I a=0,b=C*S+1;
    while(b>a+1){I x=(b+a)/2;if(Wide(x)*x<=n)a=x;else b=x;}
    return a;
}
// Floor of the scaled lower bound on the sum of absolute values.
I threshold(int q){
    I x=59*q*B*B/2,m=x/(C*C);
    return 2*(m*C*S+root(Wide(x-m*C*C)*S*S))/B;
}

using Mask=std::uint32_t;
using Wave=__m512i;
constexpr I G=512;
int h,cap;
bool control;
I grid[59],visits,hits,tried,rough,passed,target;
int l;
V column[29];
Wave waves[29];
struct Item{
    Wave w;
    I score;
    Mask bit;
};
Item side[2][29];
void fine(Mask p,Mask n){
    rough++;
    need(__builtin_popcount(p)==h && __builtin_popcount(n)==h && (p&n)==0);
    for(int k=1;k<=29;k++){
        I val=0;
        for(int i=0;i<29;i++)
            val+=grid[k*(i+1)%59]*(int(p>>i&1)-int(n>>i&1));
        if(std::abs(val)>C*S/B+2*h)return;
    }
    passed++;
    std::cout<<"match "<<l<<" "<<visits<<" "<<p<<" "<<n<<std::endl;
}
// Each side begins with its h highest scores. List the removed
// positions in decreasing order and additions in increasing order.
template<int j>
void changes(int r,int a,I room,Wave w,Mask p,Mask n){
    if constexpr(j==1){
        changes<0>(h-1,h,room,w,p,n);
    }else if(!(p&n)){
        tried++;
        if(control)std::cout<<"try "<<p<<" "<<n<<"\n";
        if(!_mm512_cmpgt_epi16_mask(_mm512_abs_epi16(w),_mm512_set1_epi16(cap)))fine(p,n);
    }
    auto L=side[j];
    for(int i=r;i>=0;i--){
        if(a==29 || L[i].score-L[a].score>room)break;
        auto w2=_mm512_sub_epi16(w,L[i].w);
        for(int k=a;k<29;k++){
            I loss=L[i].score-L[k].score;
            if(loss>room)break;
            auto w3=_mm512_add_epi16(w2,L[k].w);
            Mask bits=L[i].bit|L[k].bit;
            changes<j>(i-1,k+1,room-loss,w3,j?p^bits:p,j?n:n^bits);
        }
    }
}
void leaf(const V& t){
    ++visits;
    std::array<int,29> order;
    for(int i=0;i<29;i++)order[i]=i;
    std::sort(order.begin(),order.end(),[&](int x,int y){return t[x]<t[y];});
    I slack=-target;
    for(int i=0;i<h;i++)slack+=t[order[28-i]]-t[order[i]];
    if(slack<0)return;
    hits++;
    Mask p=0,n=0;
    auto w=_mm512_setzero_si512();
    for(int i=0;i<29;i++){
        int x=order[i],y=order[28-i];
        side[0][i]={_mm512_sub_epi16(_mm512_setzero_si512(),waves[x]),-t[x],1U<<x};
        side[1][i]={waves[y],t[y],1U<<y};
        if(i<h){
            p|=1U<<y;n|=1U<<x;
            w=_mm512_add_epi16(w,_mm512_sub_epi16(waves[y],waves[x]));
        }
    }
    changes<1>(h-1,h,slack,w,p,n);
}
void scan(int used,int start,const V& t){
    if(used==l){leaf(t);return;}
    // Strict positive prefix surplus immediately before the next one.
    int end=used==0?0:(29*used-1)/l;
    for(int j=start;j<=end;j++){
        V y;
        for(int i=0;i<29;i++)y[i]=t[i]+column[j][i];
        scan(used+1,j+1,y);
    }
}

int main(int argc,char**argv){
    need(argc==4);
    h=std::stoi(argv[1]);
    int low=std::stoi(argv[2]),high=std::stoi(argv[3]);
    control=(h==2);
    need((control && !low && !high) ||
         ((h==7||h==8) && low>=1 && low<=high && high<=14));
    cap=C*G/B+h;
    for(auto& g:grid)need(bool(std::cin>>g)&&-2*S<=g&&g<=2*S);
    for(int j=0,k=1;j<29;j++,k=2*k%59)
        for(int i=0;i<29;i++)column[j][i]=2*grid[k*(i+1)%59];
    for(int i=0;i<29;i++){
        std::int16_t row[32]={};
        for(int k=0;k<29;k++){
            I x=G*grid[(i+1)*(k+1)%59];
            I y=(x<0?-1:1)*((std::abs(x)+S/2)/S);
            need(2*std::abs(x-y*S)+2*G<S);
            row[k]=y;
        }
        waves[i]=_mm512_loadu_si512(row);
    }
    if(control){
        V t;t.fill(S);
        for(int i=0;i<29;i++){
            int b;
            need(bool(std::cin>>b) && (b==0 || b==1));
            if(b){
                l++;
                for(int j=0;j<29;j++)t[j]+=column[i][j];
            }
        }
        target=threshold(2*h)-4*l*h;
        leaf(t);
        return 0;
    }
    for(l=low;l<=high;l++){
        need(59*h*B*B<=l*C*C);
        V t;t.fill(S);
        visits=hits=tried=rough=passed=0;
        target=threshold(2*h)-4*l*h;
        scan(0,0,t);
        std::cout<<"signs "<<l<<" "<<visits<<" "<<hits<<" "<<tried<<" "<<rough<<" "<<passed<<std::endl;
    }
}
