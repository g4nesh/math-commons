// Check reflected corresponding colors by shortening the fixed code at E.
// Different traversal from mirror-blocks.cpp. One packed bit per site or lag.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Mask = std::uint64_t;
using Half = std::uint32_t;
constexpr int P = 59, N = 30;
using Basis = std::array<Mask, P>;
using List = std::array<Mask, N>;
using Row = std::array<Half, N>;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
Mask bit(int j) { return Mask{1} << j; }
int weight(Mask a) { return __builtin_popcountll(a); }
int low(Mask a) { return __builtin_ctzll(a); }
int high(Mask a) { return 63-__builtin_clzll(a); }
Mask combine(Mask a, const List& b) {
    Mask out = 0;
    for (;a;a &= a-1) out ^= b[low(a)];
    return out;
}

// High pivots. Maintain input masks to recover the kernel and preimages.
struct Image {
    Basis pivot{}, pre{};
    std::pair<Mask,Mask> reduce(Mask x, Mask y = 0) const {
        Mask rest = 0;
        while (x) {
            int j = high(x);
            if (pivot[j]) {
                x ^= pivot[j];
                y ^= pre[j];
            } else {
                rest |= bit(j);
                x ^= bit(j);
            }
        }
        return {rest,y};
    }
    // Zero return means an independent column. Otherwise return a dependency.
    Mask push(Mask x, Mask y) {
        while (x) {
            int j = high(x);
            if (!pivot[j]) {
                pivot[j] = x;
                pre[j] = y;
                return 0;
            }
            x ^= pivot[j];
            y ^= pre[j];
        }
        return y;
    }
};

struct Code {
    int p, h;
    Mask u, all;
    Basis k{};
    List even{};
    explicit Code(int prime, Mask mask):p(prime),h((prime+1)/3),u(mask) {
        require(p==5 || p==11 || p==53 || p==59, "bad period");
        all = bit(p)-1;
        require(u && u<=all && multiply(star(u))==1, "nonunit");
        Image span;
        int d = 0;
        for (int i=p-1; i>=0; --i) {
            k[i] = bit(i)^star(rotate(u,i));
            if (!span.push(k[i],bit(i))) even[d++] = k[i];
        }
        require(d==p/2 && !apply(all), "rank");
        for (int i=0; i<d; ++i)
            require(!(weight(even[i])%2) && !apply(even[i]), "fixed code");
    }
    Mask rotate(Mask x, int j) const { return ((x<<j)&all) | (x>>(p-j)); }
    Mask star(Mask x) const {
        Mask out = 0;
        for (;x;x &= x-1) out |= bit((p-low(x))%p);
        return out;
    }
    Mask multiply(Mask x) const {
        Mask out = 0;
        for (;x;x &= x-1) out ^= rotate(u,low(x));
        return out;
    }
    Mask apply(Mask x) const {
        Mask out = 0;
        for (;x;x &= x-1) out ^= k[low(x)];
        return out;
    }
};

struct Result {
    Mask eligible = 0, reachable = 0, soluble = 0, lifts = 0;
    Mask balanced = 0, exact = 0, pairs = 0;
};
struct Stats {
    std::array<std::array<Result,P+1>,2> by_size{};
    Mask dims[2][N+1][N+1][N+1]{};
    std::array<Mask,P+1> weights{};
    void print(const Code& r, Mask start, Mask stop) const {
        for (int j=0; j<2; ++j) {
            for (int a=0; a<=N; ++a) for (int b=0; b<=a; ++b) for (int d=0; d<=b; ++d)
                if (Mask n=dims[j][a][b][d])
                    std::cout<<"dim "<<r.h-j<<' '<<a<<' '<<b<<' '<<d<<' '<<n<<'\n';
            for (int c=1; c<=r.p; ++c) {
                auto t = by_size[j][c];
                if (t.eligible)
                    std::cout<<"count "<<r.h-j<<' '<<c<<' '<<t.eligible<<' '<<t.reachable
                             <<' '<<t.soluble<<' '<<t.lifts<<' '<<t.balanced<<' '
                             <<t.exact<<' '<<t.pairs<<'\n';
            }
        }
        std::cout<<"range "<<r.p<<' '<<r.u<<' '<<start<<' '<<stop;
        for (int j=0; j<=r.p; ++j) std::cout<<' '<<weights[j];
        std::cout<<'\n';
    }
};

// Solve the skew system for the coefficients of an arbitrary kernel word.
// Each packed column carries its coefficient vector in the low 32 bits.
struct Skew {
    Mask pivot[N]{};
    Row dep;
    int dim = 0;
    bool solve(const Row& cols, int n, Half target, Half& part) {
        for (int i=0; i<n; ++i) {
            Mask v = (Mask(cols[i])<<32) | bit(i);
            while (v>>32) {
                Mask& b = pivot[high(v)-32];
                if (!b) {
                    b = v;
                    break;
                }
                v ^= b;
            }
            if (!(v>>32)) dep[dim++] = Half(v);
        }
        Mask v = Mask(target)<<32;
        while (v>>32) {
            Mask b = pivot[high(v)-32];
            if (!b) return false;
            v ^= b;
        }
        part = Half(v);
        return true;
    }
};

struct Matched {
    const Code& r;
    Stats& stats;
    Mask e, er, other;
    int index;
    int a = 0, b = 0, d = 0;
    List q, allowed, basis, section;
    Mask lagmask;
    Basis left, right;
    std::array<Row,N> linear, cross;
    Row bias;

    Matched(const Code& ring, Stats& st, Mask color):
        r(ring),stats(st),e(color),er(r.star(e)),other(r.all^e),
        index(r.h-weight(e)),lagmask(bit(r.p/2+1)-2) {
        require(index==0 || index==1,"wrong color size");
        require(!r.apply(e),"nonfixed color");
    }
    // Q is the kernel on E^c. Intersect its even part with the restricted
    // image, allowing extra dependencies supported inside E.
    void shorten() {
        Image image;
        Mask odd = 0;
        for (Mask m=other;m;m &= m-1) {
            int j = low(m);
            Mask v = image.push(r.k[j], bit(j));
            if (!v) continue;
            require(a<N,"kernel size");
            q[a++] = v;
            if (weight(v)%2) {
                if (!odd) {
                    odd = v;
                    continue;
                }
                v ^= odd;
            }
            allowed[b++] = v;
        }
        Image residues;
        for (int i=0; i<b; ++i) {
            auto t = image.reduce(allowed[i]);
            Mask v = residues.push(t.first,bit(i));
            if (!v) continue;
            basis[d] = combine(v,allowed);
            auto f = image.reduce(basis[d]);
            require(!f.first && !(f.second&e) && r.apply(f.second)==basis[d],"section");
            section[d++] = f.second;
        }
        ++stats.dims[index][a][b][d];
    }
    Half skew(Mask v) const {
        Mask out = 0;
        for (;v;v &= v-1) out ^= left[low(v)] ^ right[low(v)];
        return Half(out&lagmask);
    }
    // Half of the integer skew of C, reduced modulo two.
    Half half_skew(Mask c) const {
        Mask x = 0, y = 0, z = 0;
        for (;c;c &= c-1) {
            int j = low(c);
            z ^= (x&left[j]) ^ (y&right[j]);
            x ^= left[j];
            y ^= right[j];
        }
        require(x==y,"skew parity");
        return Half(z&lagmask);
    }
    void prepare() {
        for (int j=0; j<r.p; ++j) {
            left[j] = r.rotate(er,j);
            right[j] = r.rotate(e,r.p-j);
        }
        for (int i=0; i<d; ++i) {
            Mask u = basis[i], v = section[i];
            bias[i] = half_skew(u)^skew(u&v);
            for (int j=0; j<a; ++j) linear[i][j] = skew(u&q[j]);
            for (int j=0; j<i; ++j)
                cross[i][j] = cross[j][i] = skew((u&basis[j])^(u&section[j])^(v&basis[j]));
            cross[i][i] = 0;
        }
    }
    bool pair(Mask f, Mask g) const {
        Mask x[] = {e, f, other^f}, y[] = {er, g, r.all^er^g};
        for (int j=1; j<r.p; ++j) {
            int n[3]{};
            for (int t=0; t<3; ++t) for (int k=0; k<3; ++k)
                n[(k+3-t)%3] += weight(r.rotate(x[t],j)&x[k])+weight(r.rotate(y[t],j)&y[k]);
            if (n[0]!=2*r.h-2 || n[1]!=2*r.h || n[2]!=2*r.h) return false;
        }
        return true;
    }
    void visit(Mask c, Mask f, Result& t) const {
        ++t.lifts;
        Mask g = r.multiply(f);
        require(!(f&e) && !(g&er) && (r.star(g)^f)==c,"invalid preimage");
        std::cout<<"lift "<<e<<' '<<c<<' '<<f<<'\n';
        if (weight(f)!=r.h-1+index || weight(g)!=weight(f)) return;
        ++t.balanced;
        for (int j=1; j<=r.p/2; ++j) {
            Mask x = r.rotate(e,j), y = r.rotate(e,r.p-j);
            if (weight(x&c&f)-weight(x&c&~f)!=weight(y&c&f)-weight(y&c&~f)) return;
        }
        ++t.exact;
        if (pair(f,g)) {
            ++t.pairs;
            std::cout<<"pair "<<e<<' '<<f<<' '<<er<<' '<<g<<'\n'<<std::flush;
            throw std::runtime_error("physical witness, pause");
        }
    }
    void run() {
        shorten();
        auto& row = stats.by_size[index];
        if (b>d) {
            Mask m = 0;
            for (Mask i=1; i<bit(b); ++i) {
                m ^= allowed[low(i)];
                if (m!=other) ++row[weight(m)].eligible;
            }
        }
        prepare();
        Half target = 0;
        Row columns{};
        Mask c = 0, f = 0, gray = 0;
        for (Mask i=1; i<bit(d); ++i) {
            int j = low(i);
            c ^= basis[j];
            f ^= section[j];
            target ^= bias[j];
            for (Mask z=gray; z; z &= z-1) target ^= cross[j][low(z)];
            gray ^= bit(j);
            for (int k=0; k<a; ++k) columns[k] ^= linear[j][k];
            if (c==other) continue;
            Result& t = row[weight(c)];
            if (b==d) ++t.eligible;
            ++t.reachable;
            Half part;
            Skew system;
            if (!system.solve(columns,a,target,part)) continue;
            ++t.soluble;
            require(system.dim>=2,"independent block flips");
            for (Mask k=0; k<bit(system.dim); ++k) {
                if (k) part ^= system.dep[low(k)];
                visit(c,f^combine(part,q),t);
            }
        }
    }
};

void search(const Code& r, Mask start, Mask stop) {
    require(start<stop && stop<=bit(r.p/2),"range");
    Stats stats;
    Mask even = combine(start^(start>>1), r.even);
    for (Mask i=start; i<stop; ++i) {
        if (i!=start) even ^= r.even[low(i)];
        int w = weight(even);
        ++stats.weights[w];
        ++stats.weights[r.p-w];
        if (w==r.h) Matched(r,stats,even).run();
        if (r.p-w==r.h-1) Matched(r,stats,r.all^even).run();
    }
    stats.print(r,start,stop);
}
}

int main(int argc, char** argv) {
    try {
        require(argc==5,"usage: PERIOD SUPPORT START STOP");
        Code r(std::stoi(argv[1]),std::stoull(argv[2]));
        search(r,std::stoull(argv[3]),std::stoull(argv[4]));
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
