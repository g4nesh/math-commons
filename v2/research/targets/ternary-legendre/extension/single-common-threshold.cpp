#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <iostream>
#include <algorithm>

using I=std::int64_t;
constexpr int p=59;
constexpr I scale=100000000;
int a,limit,site[10],coef[10];
I base[p],s[p][30];
I count[10]{},passed[10]{};
void check(bool ok){if(!ok)throw std::invalid_argument("input");}

void test(int n,int cost,int weight) {
    ++count[cost];
    for(int t=0;t<29;t++){
        int k=t%2==0?15+t/2:15-(t+1)/2;
        I v=0;
        for(int i=0;i<n;i++)v+=s[site[i]][k]*coef[i];
        I lo=std::max<I>(0,std::abs(v)-2*weight),b=base[k]-2;
        if((lo*lo+3*b*b)>(400*scale*scale)/(a*a))return;
    }
    ++passed[cost];
    std::cout<<cost;
    for(int i=0;i<n;++i)std::cout<<" "<<site[i]<<":"<<coef[i];
    std::cout<<"\n";
}
void visit(int n,int last,int cost,int weight,int sum) {
    // Solve the final position from the residue instead of trying all indices.
    for(int c=1;cost+c*c<=limit;++c) {
        int inv=c==1?1:c==2?30:20;
        for(int goal:{0,3,-3}) {
            int u=((goal-sum)*inv%p+p)%p;
            int j=std::min(u,p-u);
            if(j<=last || (!n && j!=u))continue;
            site[n]=j;
            coef[n]=j==u?c:-c;
            test(n+1,cost+c*c,weight+c);
        }
        if(cost+c*c==limit)break;
        for(int i=last+1;i<=28;i++) {
            site[n]=i;
            coef[n]=c;
            visit(n+1,i,cost+c*c,weight+c,sum+i*c);
            if(n){
                coef[n]=-c;
                visit(n+1,i,cost+c*c,weight+c,sum-i*c);
            }
        }
    }
}
int main(int argc,char** argv) {
    check(argc==2);
    a=std::stoi(argv[1]);
    check(a==10 || a==8);
    limit=(1600*58-6*59*a*a)/(2*59*a*a);
    for(int j=0;j<p;++j){
        check(bool(std::cin>>base[j]) && std::abs(base[j])<=scale);
    }
    for(int i=1;i<p;++i)for(int k=1;k<=29;++k)s[i][k]=base[i*k%p];
    visit(0,0,0,0,0);
    for(int i=1;i<=limit;++i)
        std::cerr<<i<<" "<<count[i]<<" "<<passed[i]<<"\n";
}
