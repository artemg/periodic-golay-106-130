// Recover the length-106 witness from bucket 2, phase 68615 of the norm search.
// c++ -O3 -std=c++17 replay106.cpp -o replay106 && ./replay106
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Pair = std::array<Word, 2>;
constexpr int p = 53, g = 23;
constexpr Word full = (Word{1} << p) - 1;
constexpr Word identity = full ^ 1; // identity in the even part of F_2[C_53]
Word bit(int j) { return Word{1} << j; }
int weight(Word x) { return __builtin_popcountll(x); }

// Cyclic rotation sends position i to i+s.
Word rotate(Word x, int s) { return ((x << s) & full) | (x >> (p-s)); }
Word dilate(Word x, int g0) {
    Word result = 0;
    for (int i = 0; i < p; ++i)
        if (x & bit(i)) result |= bit(i*g0 % p);
    return result;
}
Word product(Word x, Word y) {
    Word result = 0;
    for (int i = 0; i < p; ++i)
        if (y & bit(i)) result ^= rotate(x,i);
    return result;
}
Word power(Word x, int n) {
    Word result = identity;
    while (n) {
        if (n & 1) result = product(result,x);
        x = dilate(x,2);
        n >>= 1;
    }
    return result;
}

Word winning_support() {
    // The norm coefficients at each pair of unsigned distances d and gd
    // sum to 1 over F_2. Choose one distance per pair, with both signs.
    std::vector<Word> targets{0};
    for (int d = 1; d <= p/2; ++d) {
        int e = (g*d) % p;
        e = std::min(e,p-e);
        if (d >= e) continue;
        std::vector<Word> next;
        for (Word u : targets) {
            next.push_back(u | bit(d) | bit(p-d));
            next.push_back(u | bit(e) | bit(p-e));
        }
        targets.swap(next);
    }
    // Order the norm-target orbits by their least binary representative.
    std::set<Word> representatives;
    for (Word u : targets) {
        Word least = u;
        for (Word v = dilate(u,2); v != u; v = dilate(v,2))
            least = std::min(least,v);
        representatives.insert(least);
    }
    if (representatives.size() != 316) throw std::runtime_error("unexpected norm orbit count");
    const Word u = *std::next(representatives.begin(),2);
    // sqrt(u) is the inverse doubling of its coefficient positions.
    // h is the norm-one generator used to number phases in the original run.
    constexpr Word h = 0x154e225b43ec44;
    return product(dilate(u,(p+1)/2),power(h,68615));
}

struct SignSystem {
    Pair support{};
    std::array<std::array<Word,p>,2> variable{};
    std::array<Word,p> pivots{};
    static constexpr Word rhs = Word{1} << p;
    explicit SignSystem(Pair masks) : support(masks) {
        int label = 0;
        for (int row = 0; row < 2; ++row)
            for (int i = 0; i < p; ++i)
                if (support[row] & bit(i)) variable[row][i] = bit(label++);
        if (label != p) throw std::runtime_error("expected 53 sign variables");
    }
    void add_equation(Word coefficients, int target) {
        Word equation = coefficients | ((target & 1) ? rhs : 0);
        for (int i = p-1; i >= 0; --i) {
            if (!(equation & bit(i))) continue;
            if (!pivots[i]) { pivots[i] = equation; return; }
            equation ^= pivots[i];
        }
        if (equation & rhs) throw std::runtime_error("inconsistent sign system");
    }
    Pair solve(Word free_signs, bool homogeneous) const {
        Word solution = free_signs;
        for (int i = 0; i < p; ++i) {
            if (!pivots[i]) continue;
            int target = !homogeneous && (pivots[i] & rhs);
            if ((weight(pivots[i] & solution) + target) % 2) solution |= bit(i);
        }
        Pair negatives{};
        for (int row = 0; row < 2; ++row)
            for (int i = 0; i < p; ++i)
                if (variable[row][i] & solution) negatives[row] |= bit(i);
        return negatives;
    }
};

int entry(Word support, Word negatives, int i) {
    if (!(support & bit(i))) return 0;
    return negatives & bit(i) ? -1 : 1;
}
void print_pair(Pair support, Pair negatives) {
    // -g is the inverse of g modulo p.
    std::array<int,2*p> a{}, b{};
    for (int i = 0; i < 2*p; ++i) {
        int u = entry(support[0],negatives[0],i%p);
        int v = entry(support[1],negatives[1],((p-g)*i)%p);
        a[i] = u + (i%2 ? -v : v);
    }
    for (int i = 0; i < 2*p; ++i) {
        if (a[i] != 1 && a[i] != -1) throw std::runtime_error("invalid lift");
        b[i] = (i%2 ? -1 : 1)*a[g*i%(2*p)];
    }
    for (int s = 1; s < 2*p; ++s) {
        int residual = 0;
        for (int i = 0; i < 2*p; ++i) {
            int j = (i+s)%(2*p);
            residual += a[i]*a[j] + b[i]*b[j];
        }
        if (residual) throw std::runtime_error("nonzero periodic correlation");
    }
    for (const auto& row : {a,b}) {
        for (int x : row) std::cout << (x > 0 ? '+' : '-');
        std::cout << '\n';
    }
}

int main() {
    Word mask = winning_support();
    Pair support{mask,dilate(full ^ mask,p-g)};
    SignSystem system(support);
    std::array<Pair,p/2+1> overlap{};
    std::array<int,p/2+1> edges{};
    for (int s = 1; s <= p/2; ++s) {
        Word coefficients = 0;
        for (int row = 0; row < 2; ++row) {
            overlap[s][row] = support[row] & rotate(support[row],p-s);
            edges[s] += weight(overlap[s][row]);
            for (int i = 0; i < p; ++i)
                if (overlap[s][row] & bit(i))
                    coefficients ^= system.variable[row][i] ^ system.variable[row][(i+s)%p];
        }
        if (edges[s] % 2) throw std::runtime_error("support fails overlap parity");
        system.add_equation(coefficients,edges[s]/2);
    }
    const int sums[] = {2,7};
    int need[2]{};
    for (int row = 0; row < 2; ++row) {
        need[row] = (weight(support[row])-sums[row])/2;
        Word coefficients = 0;
        for (Word v : system.variable[row]) coefficients |= v;
        system.add_equation(coefficients,need[row]);
    }
    Pair negatives = system.solve(0,false);
    std::vector<Pair> basis;
    for (int i = 0; i < p; ++i)
        if (!system.pivots[i]) basis.push_back(system.solve(bit(i),true));

    const Word trials = bit(static_cast<int>(basis.size()));
    Word counted = 0, hits = 0;
    std::cout << "bucket=2 phase=68615 support=0x" << std::hex << mask << std::dec << '\n';
    for (Word t = 0; t < trials; ++t) {
        if (t) {
            const Pair& flip = basis[__builtin_ctzll(t)];
            for (int row = 0; row < 2; ++row) negatives[row] ^= flip[row];
        }
        if (weight(negatives[0]) != need[0] || weight(negatives[1]) != need[1]) continue;
        ++counted;
        bool exact = true;
        for (int s = 1; s <= p/2; ++s) {
            int disagree = 0;
            for (int row = 0; row < 2; ++row)
                disagree += weight(overlap[s][row] & (negatives[row] ^ rotate(negatives[row],p-s)));
            if (2*disagree != edges[s]) { exact = false; break; }
        }
        if (exact) { print_pair(support,negatives); ++hits; }
    }
    std::cout << "assignments=" << trials << " fixed_counts=" << counted << " hits=" << hits << '\n';
    return hits == 1 ? 0 : 1;
}
