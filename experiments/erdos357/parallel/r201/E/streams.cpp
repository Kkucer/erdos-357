// Independent verifier, C++17. The only input is an untrusted byte table.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U64 = std::uint64_t;
using U32 = std::uint32_t;
using Byte = unsigned char;
constexpr int NS = 1 << 21, flag = NS, maxP = 17;
constexpr int d[] = {3,4,6}, e[] = {0,3,7}, w[] = {9,6,6};
static int state(int a, int b, int c) { return (a<<12) | (b<<6) | c; }
static int part(int s, int i) { return i==0 ? s>>12 : (s>>(12-6*i))&63; }
static int pop(int x) { return __builtin_popcount(static_cast<unsigned>(x)); }
[[noreturn]] static void fail(const std::string &msg, int s=-1, int u=-1) {
    throw std::runtime_error(msg+" : "+std::to_string(s)+" -> "+std::to_string(u));
}

// Directly form keys of every contiguous subarray of the list of occupied sites.
// Full C words are indexed (old << 6) | new, so a mask tests all 64 extensions.
using Keys = std::vector<std::vector<int>>;
constexpr int keyCount = 73*256;
static Keys keys(int i, bool full) {
    int width=w[i]+(full ? d[i] : 0);
    Keys result(1<<width);
    for (int x=0; x<(1<<width); ++x) {
        int word=(i==2 && full) ? ((x>>6)|((x&63)<<6)) : x;
        for (int l=0; l<width; ++l) if ((word>>l)&1) {
            int k=0, sum=0;
            for (int r=l; r<width; ++r) if ((word>>r)&1) {
                ++k; sum+=e[i]+r;
                if (d[i]*k>72 || sum>=256) fail("key overflow");
                result[x].push_back(256*d[i]*k+sum);
            }
        }
    }
    return result;
}

struct Conflicts {
    int stride;
    std::vector<U64> data;
    Conflicts(const Keys &left, const Keys &right) :
        stride(static_cast<int>(right.size()/64)), data(left.size()*stride) {
        if (right.size()%64) fail("unaligned lookup");
        std::vector<U64> postings(keyCount*stride);
        for (int j=0; j<static_cast<int>(right.size()); ++j)
            for (int k : right[j]) postings[k*stride+j/64] |= U64(1)<<(j%64);
        for (int i=0; i<static_cast<int>(left.size()); ++i)
            for (int k : left[i]) for (int t=0; t<stride; ++t)
                data[i*stride+t] |= postings[k*stride+t];
    }
    U64 block(int i, int t) const { return data[i*stride+t]; }
    bool clash(int i, int j) const { return (block(i,j/64)>>(j%64))&1; }
};

struct Pairs {
    Conflicts ab, ac, bc;
    Pairs(const Keys &a, const Keys &b, const Keys &c) : ab(a,b), ac(a,c), bc(b,c) {}
    explicit Pairs(bool full) : Pairs(keys(0,full),keys(1,full),keys(2,full)) {}
};

static std::vector<Byte> P(NS);
static std::vector<std::size_t> beginEdge(NS+1);
static std::vector<U32> edge; // low 21 bits = target, bit 21 = slack (0 or 1)
static std::vector<int> vertices;
static void domain(const char *file) {
    std::ifstream in(file,std::ios::binary);
    if (!in.read(reinterpret_cast<char*>(P.data()),NS) || in.peek()!=EOF || in.bad())
        fail("expected exactly 2^21 bytes");
    Pairs bad(false);
    int high=0;
    for (int s=0; s<NS; ++s) {
        int a=part(s,0), b=part(s,1), c=part(s,2);
        bool invalid=bad.ab.clash(a,b) || bad.ac.clash(a,c) || bad.bc.clash(b,c);
        if (invalid ? P[s]!=255 : P[s]>maxP) fail("domain or range",s);
        if (!invalid) { vertices.push_back(s); high=std::max(high,int(P[s])); }
    }
    std::cout << "states " << vertices.size() << " maxP " << high << std::endl;
}

static void allEdges() {
    Pairs bad(true);
    std::array<U64,69> hist{};
    U64 tested=0, discarded=0;
    for (int s=0; s<NS; ++s) {
        beginEdge[s]=edge.size();
        if (P[s]==255) continue;
        int a=part(s,0), b=part(s,1), c=part(s,2);
        for (int x=0; x<8; ++x) for (int y=0; y<16; ++y) {
            int A=a|(x<<9), B=b|(y<<6);
            U64 good = bad.ab.clash(A,B) ? 0 : ~(bad.ac.block(A,c)|bad.bc.block(B,c));
            discarded+=64-__builtin_popcountll(good);
            const int base=state(A>>3,B>>4,0);
            const int credit=51+P[s]-4*pop(x)-8*pop(y);
            while (good) {
                int z=__builtin_ctzll(good); good &= good-1;
                int u=base|z;
                if (P[u]==255) fail("invalid target",s,u);
                int loss=credit-4*pop(z)-P[u];
                if (loss<0 || loss>68) fail("Bellman inequality",s,u);
                ++tested; ++hist[loss];
                if (loss<=1) edge.push_back(U32(u+loss*flag));
            }
        }
    }
    beginEdge[NS]=edge.size();
    if (tested+discarded!=U64(vertices.size())*8192) fail("extension accounting");
    std::cout << "legal edges " << tested << " rejected " << discarded
              << " loss0 " << hist[0] << " loss1 " << hist[1] << std::endl;
}

// Prove equality to Bellman iteration from zero using least attaining depths.
static void attainment() {
    std::vector<int> depth(NS,-1);
    std::array<int,31> count{};
    for (int s : vertices) if (!P[s]) { depth[s]=0; ++count[0]; }
    for (int j=1; j<=30; ++j) for (int s : vertices) if (depth[s]<0) {
        for (auto i=beginEdge[s]; i<beginEdge[s+1]; ++i) {
            U32 u=edge[i];
            if (u<flag && depth[u]>=0 && depth[u]<j) {
                depth[s]=j; ++count[j]; break;
            }
        }
    }
    for (int s : vertices) if (depth[s]<0) fail("not attained by round 30",s);
    std::cout << "attainment depths 0..30";
    for (int x : count) std::cout << ' ' << x;
    std::cout << std::endl;
}

// Over the whole path use prefix sums of occupied offsets (not the local masks).
// Resetting a row's count on return restores its earlier prefix exactly.
struct Row {
    int ps[73]{}, n=0;
    void append(int mask, int start) {
        while (mask) {
            int j=__builtin_ctz(static_cast<unsigned>(mask)); mask &= mask-1;
            if (n==72) fail("row longer than 72");
            ps[n+1]=ps[n]+start+j; ++n;
        }
    }
    int sum(int pos, int len) const { return ps[pos+len]-ps[pos]; }
};
static bool match(const Row &a, int da, const Row &b, int db) {
    for (int k=1; k<=a.n; ++k) {
        if ((k*da)%db) continue;
        int l=k*da/db;
        if (l>b.n) break;
        int i=0, j=0;
        while (i+k<=a.n && j+l<=b.n) {
            int x=a.sum(i,k), y=b.sum(j,l);
            if (x==y) return true;
            if (x<y) ++i; else ++j;
        }
    }
    return false;
}

struct Search {
    int len;
    std::array<int,11> slack{};
    std::array<U64,12> visits{}, extensions{}, rejected{};
    std::array<int,12> path{};
    std::vector<std::vector<Byte>> possible;
    Row row[3];
    explicit Search(int n) : len(n), possible(n+1,std::vector<Byte>(NS)) {
        if (len==11) slack[5]=1; // only after the six-step proof succeeds
        else if (len!=6) fail("wrong length");
    }
    void dfs(int t, int s) {
        ++visits[t]; path[t]=s;
        if (t==len) {
            std::cerr << "unexcluded path (states):";
            for (int i=0; i<=len; ++i) std::cerr << ' ' << path[i];
            std::cerr << std::endl;
            fail("finite test inconclusive",path[0],s);
        }
        for (auto h=beginEdge[s]; h<beginEdge[s+1]; ++h) {
            U32 z=edge[h];
            int u=z&(NS-1);
            if (int(z>>21)!=slack[t] || !possible[t+1][u]) continue;
            ++extensions[t];
            int saved[3];
            for (int i=0; i<3; ++i) {
                saved[i]=row[i].n;
                row[i].append(part(u,i)>>(w[i]-d[i]), e[i]+w[i]+t*d[i]);
            }
            if (match(row[0],3,row[1],4) || match(row[0],3,row[2],6) ||
                match(row[1],4,row[2],6)) ++rejected[t];
            else dfs(t+1,u);
            for (int i=0; i<3; ++i) row[i].n=saved[i];
        }
    }
    void run() {
        // Necessary suffix test, deliberately ignoring all earlier bits.
        for (int s : vertices) possible[len][s]=1;
        for (int t=len-1; t>=0; --t) for (int s : vertices) {
            for (auto i=beginEdge[s]; i<beginEdge[s+1]; ++i) {
                U32 z=edge[i];
                if (int(z>>21)==slack[t] && possible[t+1][z&(NS-1)]) {
                    possible[t][s]=1; break;
                }
            }
        }
        for (int s : vertices) if (possible[0][s]) {
            for (int i=0; i<3; ++i) {
                row[i].n=0; row[i].append(part(s,i),e[i]);
            }
            dfs(0,s);
        }
        for (int t=0; t<len; ++t) {
            if (extensions[t]!=rejected[t]+visits[t+1]) fail("DFS accounting");
            std::cout << "length " << len << " depth " << t << " live " << visits[t]
                      << " extended " << extensions[t] << " key conflicts " << rejected[t] << '\n';
        }
        std::cout << "length " << len << " survivors " << visits[len] << std::endl;
    }
};

// Exact check of all floor/endpoint terms. Inside 3m the allowed error is 33.
static void ladders(int block, int loss, int num, int den) {
    const int period=24*block;
    int worst=-100000000, arg=-1;
    for (int n=0; n<=2*period; ++n) {
        int lo=n/8-2, hi=n/6-2, steps=hi-lo;
        int gap=0;
        const int L[]={3*n/8,n/2,3*n/4}, R[]={n/2,2*n/3,n};
        for (int i=0; i<3; ++i) {
            int start=d[i]*lo+e[i]+w[i], end=d[i]*hi+e[i]+w[i];
            int uncovered=std::max(0,start-1-L[i])+std::max(0,R[i]-end+1);
            int actual=0;
            for (int j=L[i]+1; j<=R[i]; ++j) if (j<start || j>=end) ++actual;
            if (actual>uncovered) fail("endpoint coverage",n,i);
            gap+=(i==1 ? 2 : 1)*uncovered;
        }
        int capacity=2*(n-3*n/4)+3*(3*n/4-2*n/3)+(2*n/3-n/2);
        int bound4=4*(capacity+gap)+51*steps-loss*(steps/block)+17;
        int excess=den*bound4-12*num*n;
        if (excess>33*4*den) fail("ladder error",n,excess);
        if (excess>worst) { worst=excess; arg=n; }
    }
    if (den*(4*22*block+51*block-loss)!=12*num*period) fail("periodic slope");
    std::cout << "block " << block << " slope " << num << '/' << den
              << " max excess in 3m " << worst << '/' << 4*den << " at " << arg << '\n';
}

int main(int argc, char **argv) {
    try {
        if (argc!=2) fail("usage: streams table.bin");
        domain(argv[1]); allEdges(); attainment();
        Search(6).run(); Search(11).run();
        ladders(6,1,833,1728); ladders(11,2,509,1056);
        std::cout << "E_STREAMS_OK" << std::endl;
        return 0;
    } catch (const std::exception &err) {
        std::cerr << err.what() << std::endl; return 1;
    }
}
