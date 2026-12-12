// Independent check using site equations for both masks and lag counts.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U=std::uint64_t;
using I=std::int64_t;
constexpr U J=(U(1)<<59)-1;
constexpr I scale=I(1)<<36;
I cap=120;
U count=0,reps=0,assignments=0,balanced=0,hits=0,checksum=0,rank[30]={},rejected[59]={};
U eq[60],opposite[29],inconsistent=0;
int weight=19;
bool adjoint=false;
I coefficient[59][58],offset[59];
void require(bool ok) {if(!ok) throw std::runtime_error("even-phase59 direct");}

void initialize() {
    U residues=0;
    for(int i=1;i<59;i++) residues|=U(1)<<(i*i%59);
    // The nonsquares give the chosen cube root.
    U r=(J^1)^residues;
    require(r==420134283961986372);
    for(int i=0;i<59;i++) {
        eq[i]=U(1)<<((59-i)%59);
        for(int j=0;j<59;j++) if((r>>((i+59-j)%59))&1) eq[i]^=U(1)<<j;
    }
    eq[59]=J;
    int z=1;
    for(auto& v:opposite) {
        v=(U(1)<<z)|(U(1)<<(59-z));
        z=4*z%59;
    }
    I cosine[177];
    for(auto& v:cosine) require(bool(std::cin>>v));
    for(int k=1;k<59;k++) {
        offset[k]=59*scale;
        for(int j=0;j<29;j++) {
            int w=3*(j+1)*k;
            I base=cosine[(w+118)%177];
            offset[k]+=59*base;
            coefficient[k][2*j]=cosine[w%177]-base;
            coefficient[k][2*j+1]=cosine[(w+59)%177]-base;
        }
    }
}

// Solve the 59 coefficient equations and even parity on the allowed sites.
bool solve(U allowed,U offset,U& start,std::vector<U>& out) {
    U piv[59]={},free=allowed;
    unsigned rhs[59]={};
    for(int i=0;i<60;i++) {
        // Parity of B is always even, including when the offset is odd.
        unsigned v=i<59 ? __builtin_parityll(eq[i]&offset) : 0;
        U row=eq[i]&allowed;
        while(row) {
            int k=63-__builtin_clzll(row);
            if(!piv[k]) {
                piv[k]=row;
                rhs[k]=v;
                free^=U(1)<<k;
                break;
            }
            row^=piv[k];
            v^=rhs[k];
        }
        if(!row && v) return false;
    }
    start=0;
    for(int i=0;i<59;i++)
        if(rhs[i]^__builtin_parityll(piv[i]&start)) start|=U(1)<<i;
    require(!(start&~allowed) && !__builtin_parityll(start));
    for(int i=0;i<59;i++) require(!__builtin_parityll(eq[i]&(start^offset)));
    for(;free;free&=free-1) {
        U x=free&-free;
        for(int k=0;k<59;k++) if(__builtin_parityll(piv[k]&x)) x|=U(1)<<k;
        for(U row:eq) require(!__builtin_parityll(row&x));
        out.push_back(x);
    }
    return true;
}

void check(U A,U B) {
    require(!(A&B));
    ++balanced;
    checksum+=A*(B+1);
    U C=J^A^B;
    auto shift=[](U m,int s){return (m>>s)|((m&((U(1)<<s)-1))<<(59-s));};
    I digits[58];
    for(int j=0;j<29;j++) {
        U a=shift(A,j+1),b=shift(B,j+1),c=J^a^b;
        int n=__builtin_popcountll((a&A)|(b&B)|(c&C));
        int h=__builtin_popcountll((b&A)|(c&B)|(a&C));
        require((2*h+n-59)%3==0);
        if(!adjoint) require(n%2 && (2*h+n-59)%6==0);
        digits[2*j]=n;
        digits[2*j+1]=h;
    }
    for(int k=1;k<59;k++) {
        I power=offset[k];
        for(int j=0;j<58;j++) power+=coefficient[k][j]*digits[j];
        if(power>cap*scale+1711) {++rejected[k];return;}
    }
    ++hits;
    std::cout<<"H "<<A<<" "<<B<<"\n";
}

void visit(U A) {
    ++count;
    unsigned word=0;
    for(int i=0;i<29;i++) word|=unsigned(__builtin_parityll(A&opposite[i]))<<i;
    for(int i=1;i<29;i++)
        if((((word<<i)&((1u<<29)-1))|(word>>(29-i)))<word) return;
    ++reps;
    U available=J^A;
    if(weight==19) available&=available-1;
    U offset=0,B;
    if(adjoint)
        for(int j=0;j<59;j++) offset|=((A>>j)&1)<<((59-j)%59);
    std::vector<U> base;
    if(!solve(available,offset,B,base)) {++inconsistent; return;}
    ++rank[base.size()];
    assignments+=U(1)<<base.size();
    for(unsigned i=0;i<(1u<<base.size());i++) {
        if(i) B^=base[__builtin_ctz(i)];
        if(__builtin_popcountll(B)==20) check(A,B);
    }
}

int main(int argc,char** argv) {
    if(argc>=2) cap=std::stoi(argv[1]);
    if(argc==3) {adjoint=true; weight=std::stoi(argv[2]);}
    require(argc<=3 && 120<=cap && cap<=144 && (weight==19 || weight==20));
    initialize();
    std::vector<U> basis;
    U origin;
    require(solve(J,0,origin,basis) && !origin && basis.size()==29);
    std::vector<U> left(1,weight==19 ? J : 0),right(1,0);
    for(unsigned i=0;i<29;i++) {
        auto& list=i<14?left:right;
        int n=list.size();
        for(int j=0;j<n;j++) list.push_back(list[j]^basis[i]);
    }
    for(U a:left) for(U b:right) if(__builtin_popcountll(a^b)==weight) visit(a^b);
    require(count==29*reps);
    if(adjoint) std::cout<<"I "<<inconsistent<<"\n";
    std::cout<<"D";
    for(auto x:rank) std::cout<<' '<<x;
    std::cout<<"\nR";
    for(auto x:rejected) std::cout<<' '<<x;
    std::cout<<"\nS "<<count<<" "<<reps<<" "<<assignments<<" "<<balanced<<" "<<hits<<" "<<checksum<<"\n";
}
