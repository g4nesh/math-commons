// Independent inventory, constraint ranks and two-list physical checks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Word=std::uint64_t;
constexpr int p=59;
constexpr Word b(int j) { return Word{1}<<j; }
constexpr Word all=b(p)-1;
void need(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
int pop(Word m) { return __builtin_popcountll(m); }
int first(Word m) { return __builtin_ctzll(m); }
Word move(Word m,int d) { return ((m>>d)|(m<<(p-d)))&all; }
Word multiply(Word a,Word u) {
    Word y=0;
    for (;u;u&=u-1) y^=move(a,p-first(u));
    return y;
}
Word reflect(Word a) {
    Word out=0;
    for (;a;a&=a-1) out|=b((p-first(a))%p);
    return out;
}
int centered(Word x) {
    int sum=0,sq=0;
    for (Word m=x;m;m&=m-1) sum+=first(m);
    int center=0;
    while ((sum-center*19)%p) ++center;
    for (;x;x&=x-1) {
        int d=first(x)-center;
        sq+=d*d;
    }
    return sq%p;
}

struct Case { Word a,b; int target; };
using Entry=std::pair<Word,Word>;
using Parts=std::array<std::vector<Entry>,11>;

Parts split(int lo,int hi,Word u) {
    Parts groups;
    for (Word s=0;s<b(hi-lo);++s) if (pop(s)<=10) {
        Word mask=s<<lo;
        mask |= reflect(mask);
        groups[pop(s)].push_back({mask,multiply(mask,u)});
    }
    return groups;
}

Word variables(Word a,int k) {
    Word m=a^all;
    if (k==19) m ^= b(first(m));
    return m;
}

// The input to the system is a vector of equations, one per forbidden
// output site and one for the parity of the unknown input mask.
std::pair<int,bool> dimension(Word a,Word y,Word u,int k) {
    Word sites=variables(a,k), r=reflect(u);
    std::vector<Word> rows;
    for (;y;y&=y-1) rows.push_back(sites & move(r,p-first(y)));
    rows.push_back(sites | ((k==20)?b(p):0));
    int rank=0;
    for (Word v=sites;v;v&=v-1) {
        Word j=b(first(v));
        auto it=std::find_if(rows.begin()+rank,rows.end(),[j](Word x){return (j&x)!=0;});
        if (it==rows.end()) continue;
        std::swap(*it,rows[rank]);
        for (int i=rank+1;i<=k;++i)
            if (rows[i]&j) rows[i]^=rows[rank];
        ++rank;
    }
    bool ok=std::all_of(rows.begin()+rank,rows.end(),[](Word row){return row==0;});
    return {pop(sites)-rank,ok};
}

void inventory(Word u,int k) {
    Parts left=split(1,15,u), right=split(15,30,u);
    std::array<bool,p> square{};
    for (int i=0;i<p;++i) square[(i*i)%p]=true;
    std::vector<Case> data;
    int masks=0,valid=0;
    for (int i=0;i<=k/2;++i)
        for (auto [a,x]:left[i]) for (auto [c,z]:right[k/2-i]) {
            ++masks;
            Word y=x^z^(k==19 ? u:0);
            if (pop(y)!=k) continue;
            ++valid;
            Word word=a|c|(k%2);
            int t=k==19 ? (2*p-centered(word)-centered(y))%p : -1;
            if (k==19 && !square[t]) continue;
            data.push_back({word,y,t});
        }
    auto key=[](Word a){return a & (b(30)-1);};
    std::sort(data.begin(),data.end(),[&](Case a,Case c){return key(a.a)<key(c.a);});
    for (auto [a,y,t]:data) {
        auto [d,possible]=dimension(a,y,u,k);
        std::cout<<a<<' '<<y<<' '<<t<<' '<<d<<' '<<possible<<'\n';
    }
    std::cout<<"inventory "<<masks<<' '<<valid<<' '<<data.size()<<'\n';
}

// For a chosen mask split F between two intervals and match the forbidden
// positions in U F. Test all three same-letter and forward transitions.
bool transitions(Word a,Word f,Word y,Word g,int d) {
    Word c=all^a^f,z=all^y^g;
    auto hits=[d](Word i,Word j) {return pop(i&move(j,d));};
    if (hits(a,a)+hits(f,f)+hits(c,c)+hits(y,y)+hits(g,g)+hits(z,z)!=38) return false;
    return hits(a,f)+hits(f,c)+hits(c,a)+hits(y,g)+hits(g,z)+hits(z,y)==40;
}

void join(Word u,int k,Word a) {
    Word y=multiply(a,u), sites=variables(a,k);
    need(pop(a)==k && pop(y)==k && reflect(a)==a && pop(sites)==39,"inventory mask");
    using Counts=std::array<Word,32>;
    Counts counts{};
    auto key=[y](Word z){
        unsigned r=0;
        for (Word m=y;m;m&=m-1) r=(r<<1)|((z>>first(m))&1);
        return r;
    };
    std::vector<int> head(b(k),-1),link(b(19));
    auto generate=[&](int n) {
        std::vector<Entry> half(b(n));
        for (int j=0;j<n;++j) {
            Word t=b(first(sites)),w=multiply(t,u);
            sites^=t;
            for (int i=0;i<(1<<j);++i)
                half[i+(1<<j)]={half[i].first|t,half[i].second^w};
        }
        return half;
    };
    std::vector<Entry> left=generate(19);
    for (int i=0;i<int(left.size());++i) {
        unsigned r=key(left[i].second);
        link[i]=head[r];
        head[r]=i;
    }
    for (auto [x,z]:generate(20)) {
        for (int i=head[key(z)];i>=0;i=link[i]) {
            Word f=x|left[i].first, g=z^left[i].second;
            if (pop(f)%2!=(39-k)%2) continue;
            ++counts[0];
            if (pop(f)!=39-k) continue;
            ++counts[1];
            if (pop(g)!=39-k) continue;
            ++counts[2];
            for (int d=1;d<=29 && transitions(a,f,y,g,d);++d) ++counts[2+d];
        }
    }
    auto [d,possible]=dimension(a,y,u,k);
    need(!sites && counts[0]==(possible?b(d):0),"join coverage");
    std::cout<<"case "<<a<<' '<<y<<' '<<d;
    for (Word n:counts) std::cout<<' '<<n;
    std::cout<<'\n';
}
}

int main(int argc,char** argv) {
    try {
        need(argc==4,"usage: list|join SUPPORT 19|20");
        Word u=std::stoull(argv[2]);
        int k=std::stoi(argv[3]);
        need((k==19 || k==20) && u<=all && pop(u)==13 && multiply(u,reflect(u))==1,"operator");
        std::string action=argv[1];
        if (action=="list") inventory(u,k);
        else if (action=="join") {
            Word m;
            while (std::cin>>m) join(u,k,m);
            need(std::cin.eof(),"input");
        } else throw std::runtime_error("action");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
