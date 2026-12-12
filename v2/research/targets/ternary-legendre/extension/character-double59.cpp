// Period 59 with a doubled agreement deviation and winding 2 times the quadratic character.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using I=std::int64_t;
using U=std::uint64_t;
using Vec=std::array<int,30>;
constexpr I S=I(1)<<36;
// Relax 20-sqrt(177) to 6.7. The small positive control uses 12.
int bound=67,last=29;
void need(bool ok){if(!ok)throw std::runtime_error("doubled agreement");}
struct List{
    int n=0,sq=0;
    std::array<int,7> at{};
};
using Group=std::vector<List>;
std::array<I,59> grid;
int scale;
Vec wave[30];
void lists(std::array<Group,17>& out,int budget,int target,int start,List a){
    if(a.sq+target-a.n>budget)return;
    if(a.n==target){out[a.sq].push_back(a);return;}
    int j=a.n++;
    for(int i=start;i<=last;i++){
        int t=0;
        while(t<j && i==a.at[j-1-t])t++;
        if(t>=2)continue;
        a.at[j]=i;
        a.sq+=2*t+1;
        lists(out,budget,target,i,a);
        a.sq-=2*t+1;
    }
}
void add(Vec &v,const List &a,int sign){
    for(int i=0;i<a.n;i++)for(int k=1;k<30;k++)v[k]+=sign*wave[a.at[i]][k];
}
U passed=0,survivors=0;
void verify(int m,const List &p,const List &n){
    passed++;
    Vec a{};
    a[1]=m;
    for(int i=0;i<p.n;i++)a[p.at[i]]++;
    for(int i=0;i<n.n;i++)a[n.at[i]]--;
    int sum=0,q=0;
    for(int x:a){sum+=x;q+=x*x;}
    need(!sum && q==m*m+p.sq+n.sq && q<=16);
    for(int k=1;k<=29;k++){
        I val=0;
        for(int i=1;i<=29;i++)val+=a[i]*grid[i*k%59];
        if(std::abs(val)>I(bound)*S/10+14)return;
    }
    if(std::none_of(a.begin(),a.end(),[](int x){return x%2!=0;}))return;
    survivors++;
    std::cout<<"H";
    for(int j=1;j<=29;j++)std::cout<<" "<<a[j];
    std::cout<<"\n";
}
void join(int m,const Group& pos,const Group& neg){
    auto x=pos.front(),y=neg.front();
    int L=2*scale*x.n,span=2*L+2;
    int words=(pos.size()+63)/64;
    std::vector<U> data((30*span+30)*words);
    auto get=[&](int k,int t){return data.data()+(k*span+std::clamp(t+L+1,0,span-1))*words;};
    auto avoid=[&](int j){return data.data()+(30*span+j)*words;};
    for(unsigned i=0;i<pos.size();i++){
        Vec val{};
        add(val,pos[i],1);
        U bit=U(1)<<(i%64);
        for(int j=0;j<pos[i].n;j++)avoid(pos[i].at[j])[i/64]|=bit;
        for(int k=1;k<30;k++)get(k,val[k])[i/64]|=bit;
    }
    for(int k=1;k<=29;k++)for(int t=-L+1;t<=L;t++){
        U *v=get(k,t),*prev=get(k,t-1);
        for(int w=0;w<words;w++)v[w]|=prev[w];
    }
    // Rounded per-site contributions have error at most 1/2.
    int ceiling=(bound*scale+5*(m+x.n+y.n))/10;
    std::vector<U> bits(words);
    U old=passed,hits=survivors;
    for(const List& b:neg){
        Vec lim{};
        add(lim,b,1);
        for(int k=1;k<=29;k++)lim[k]+=ceiling-m*wave[1][k];
        auto *b0=get(1,lim[1]);
        std::copy(b0,b0+words,bits.begin());
        bool empty=false;
        for(int t=1;t<29;t++){
            int k=t%2?30-(t+1)/2:1+t/2;
            if(lim[k]>=L)continue;
            U *v=get(k,lim[k]);
            U any=0;
            for(int w=0;w<words;w++){bits[w]&=v[w];any|=bits[w];}
            if(!any){empty=true;break;}
        }
        if(empty)continue;
        for(int j=0;j<b.n;j++){
            auto *v=avoid(b.at[j]);
            for(int w=0;w<words;w++)bits[w]&=~v[w];
        }
        for(int w=0;w<words;w++)
            for(U z=bits[w];z;z&=z-1)
                verify(m,pos[w*64+__builtin_ctzll(z)],b);
    }
    std::cout<<"S "<<m<<" "<<x.n<<" "<<x.sq<<" "<<y.n<<" "<<y.sq<<" "
             <<pos.size()<<" "<<neg.size()<<" "<<passed-old<<" "<<survivors-hits<<std::endl;
}
int main(int argc,char**argv){
    need(argc==3);
    auto mode=std::string(argv[2]);
    need(mode=="all"||mode=="control");
    if(mode=="control"){last=11;bound=120;}
    scale=std::stoi(argv[1]);
    need(scale==8 || scale==16);
    for(I& t:grid)need(bool(std::cin>>t)&&-2*S<=t&&t<=2*S);
    for(int j=1;j<=29;j++)for(int k=1;k<=29;k++){
        I t=grid[j*k%59]*scale;
        I z=(std::abs(t)+S/2)/S*(t<0?-1:1);
        need(2*std::abs(t-z*S)+2*scale<S);
        wave[j][k]=z*(k<=14?1:-1);
    }
    const int m=2;
    for(int p=0;p<=5;p++){
        std::array<Group,17> a,b;
        lists(a,16-m*m-m-p,p,2,List{});
        lists(b,16-m*m-p,p+m,2,List{});
        for(int i=0;i<=16;i++)for(int j=0;j<=16;j++)
            if(i+j+m*m<=16 && !a[i].empty() && !b[j].empty())join(m,a[i],b[j]);
    }
    std::cout<<"T "<<passed<<" "<<survivors<<"\n";
}
