// Enumerate the signs of the real spectrum at period 59.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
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
struct Shape{int q,n,m,p,r; I target,hits=0,tried=0,passed=0;};
std::vector<Shape> shapes;
int l;
bool control;
I grid[59],visits;
V column[29];
// The suffix maximizing the dot product is sorted. Four cutoffs
// give the starts of the values -1, 0, 1, 2. Placing a larger
// value at i shifts the start of each crossed layer up by one.
using Cuts=std::array<int,4>;
std::array<int,29> order,a;
V z;
void direct(Shape& f){
    f.tried++;
    if(control){
        std::cout<<"try";
        for(int x:{2,-2,1,-1})
            std::cout<<" "<<(std::find(a.begin(),a.end(),x)-a.begin()+1);
        std::cout<<"\n";
    }
    for(int k=1;k<=29;k++){
        I y=0;
        for(int i=0;i<29;i++)y+=grid[k*(i+1)%59]*a[i];
        if(std::abs(y)>C*S/B+f.m+f.n+f.p+f.r)return;
    }
    f.passed++;
    std::cout<<"match "<<l<<" "<<f.q;
    for(auto v:a)std::cout<<" "<<v;
    std::cout<<std::endl;
}
void assign(Shape& f,int i,Cuts cuts,I slack){
    if(i==29){direct(f);return;}
    int prev=i;
    for(int j=0;j<4;j++){
        int k=cuts[j];
        if(k>prev){
            a[order[i]]=j-2;
            assign(f,i+1,cuts,slack);
        }
        if(k==29)return;
        prev=k;
        cuts[j]++;
        slack-=z[k]-z[i];
        if(slack<0)return;
    }
    a[order[i]]=2;
    assign(f,i+1,cuts,slack);
}
void leaf(const V& t){
    ++visits;
    for(int i=0;i<29;i++)order[i]=i;
    std::sort(order.begin(),order.end(),[&](int x,int y){return t[x]<t[y];});
    for(int i=0;i<29;i++)z[i]=t[order[i]];
    I u[30]={};
    for(int i=0;i<29;i++)u[i+1]=u[i]+z[i];
    for(auto& f:shapes){
        I score=2*u[29]-u[29-f.p]-u[29-f.r]-u[f.n]-u[f.m];
        if(score<f.target)continue;
        ++f.hits;
        assign(f,0,{f.n,f.m,29-f.p,29-f.r},score-f.target);
    }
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
int main(int argc,char** argv){
    control=argc==2&&std::string(argv[1])=="--control";
    need(argc==1||control);
    for(auto& g:grid)need(bool(std::cin>>g)&&-2*S<=g&&g<=2*S);
    for(int j=0,k=1;j<29;j++,k=2*k%59)
        for(int i=0;i<29;i++)column[j][i]=2*grid[k*(i+1)%59];
    if(control){
        V t;t.fill(S);
        for(int j=0;j<29;j++){
            int x;
            need(bool(std::cin>>x)&&(x==0||x==1));
            if(x){
                l++;
                for(int i=0;i<29;i++)t[i]+=column[j][i];
            }
        }
        shapes.push_back({10,1,2,2,1,threshold(10)-12*l});
        leaf(t);
        return 0;
    }
    for(l=14;l>=12;l--){
        shapes.clear();
        for(int q=18;q<=20;q+=2){
            if(59*q*B*B>2*l*C*C)continue;
            for(int n=0;n<=q/4;n++)for(int r=0;r<=q/4-n;r++){
                int w=q/2-n-r, m=w-n,p=w-r;
                if(m<n||p<r||m+p>29||(m==n&&p==r))continue;
                shapes.push_back({q,n,m,p,r,threshold(q)-4*l*w});
            }
        }
        V t;t.fill(S);visits=0;scan(0,0,t);
        std::cout<<"signs "<<l<<" "<<visits<<std::endl;
        for(auto f:shapes)std::cout<<f.q<<" "<<f.n<<" "<<f.r<<" "<<f.hits<<" "<<f.tried<<" "<<f.passed<<std::endl;
    }
}
