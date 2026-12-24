// Cross-check of the DFS enumerator by a completely different method: segmented sigma sieve over
// all k <= sqrt(X). Computes count, sum(h) mod 2^64 and sum(mix(h)) mod 2^64 over non-squarefree k
// with h = k*sigma(k) <= X. These must equal chk's COUNT line.
// usage: segsig X THREADS
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef unsigned int u32;
static inline u64 mix(u128 h) {
    u64 lo = (u64)h, hi = (u64)(h >> 64);
    u64 x = lo ^ (hi * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL);
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
    return x;
}
static u128 parse128(const char* s) { u128 r = 0; for (; *s; s++) { if (*s == 'e') { int e = atoi(s + 1); while (e--) r *= 10; break; } r = r * 10 + (*s - '0'); } return r; }
int main(int argc, char** argv) {
    u128 X = parse128(argv[1]); int T = atoi(argv[2]);
    u64 K = (u64)sqrtl((long double)X); while ((u128)(K + 1) * (K + 1) <= X) K++; while ((u128)K * K > X) K--;
    u64 R = (u64)sqrtl((long double)K) + 2;
    vector<u32> pr; { vector<char> c(R + 1, 1); for (u64 i = 2; i <= R; i++) if (c[i]) { pr.push_back(i); for (u64 j = i * i; j <= R; j += i) c[j] = 0; } }
    const u64 SEG = 1 << 18;
    u64 nseg = K / SEG + 1;
    atomic<u64> next(0);
    vector<u64> C(T), SH(T), SG(T);
    auto work = [&](int t) {
        vector<u64> prod(SEG); vector<u64> sig(SEG); vector<char> nsq(SEG);
        u64 c = 0, sh = 0, sg = 0;
        for (;;) {
            u64 s = next++; if (s >= nseg) break;
            u64 L = s * SEG, n = min(SEG, K + 1 - L);
            if (L > K) break;
            for (u64 i = 0; i < n; i++) { prod[i] = 1; sig[i] = 1; nsq[i] = 0; }
            for (u32 p : pr) {
                if ((u64)p * p > L + n) break;
                u64 st = (L + p - 1) / p * p; if (st == 0) st = p;
                u64 tt = st / p;            // multiplier t
                u64 cm = tt % p;            // t mod p
                for (u64 m = st; m < L + n; m += p, tt++, cm++) {
                    if (cm == p) cm = 0;
                    u64 i = m - L;
                    if (cm != 0) { prod[i] *= p; sig[i] *= (p + 1); }
                    else {
                        u64 pe = p, ss = 1 + p, x = tt;
                        while (x % p == 0) { x /= p; pe *= p; ss += pe; }
                        prod[i] *= pe; sig[i] *= ss; nsq[i] = 1;
                    }
                }
            }
            for (u64 i = 0; i < n; i++) {
                u64 k = L + i; if (k < 2 || !nsq[i]) continue;
                u64 r = k / prod[i];
                u128 sg2 = sig[i]; if (r > 1) sg2 *= (r + 1);
                u128 h = (u128)k * sg2;
                if (h <= X) { c++; sh += (u64)h; sg += mix(h); }
            }
        }
        C[t] = c; SH[t] = sh; SG[t] = sg;
    };
    vector<thread> th; for (int t = 0; t < T; t++) th.emplace_back(work, t); for (auto& x : th) x.join();
    u64 c = 0, sh = 0, sg = 0; for (int t = 0; t < T; t++) { c += C[t]; sh += SH[t]; sg += SG[t]; }
    printf("K=%llu nonsq count %llu sumh %llu sumg %llu\n", K, c, sh, sg);
}
