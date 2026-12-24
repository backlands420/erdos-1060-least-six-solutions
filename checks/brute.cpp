// Brute force: sigma sieve for k <= sqrt(X), X < 1.8e19. Reports count/checksums of non-squarefree h,
// groups with >= THR non-squarefree preimages, full f histogram, least n>1 with f=r, squarefree collisions.
// usage: brute X THR OUTPREFIX
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128;
static inline u64 mix(u128 h) {
    u64 lo = (u64)h, hi = (u64)(h >> 64);
    u64 x = lo ^ (hi * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL);
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
    return x;
}
int main(int argc, char** argv) {
    u64 X = strtoull(argv[1], 0, 10); int THR = atoi(argv[2]); string out = argv[3];
    u64 K = (u64)sqrtl((long double)X) + 2;
    vector<u64> sig(K + 1, 0);
    for (u64 d = 1; d <= K; d++) for (u64 j = d; j <= K; j += d) sig[j] += d;
    vector<char> sqf(K + 1, 1);
    for (u64 p = 2; p * p <= K; p++) for (u64 j = p * p; j <= K; j += p * p) sqf[j] = 0;
    vector<u64> v; // (h<<1)|nonsq
    u64 cnt = 0, sumh = 0, sumg = 0;
    for (u64 k = 1; k <= K; k++) {
        u128 h = (u128)k * sig[k];
        if (h > X) continue;
        v.push_back(((u64)h << 1) | (sqf[k] ? 0 : 1));
        if (!sqf[k]) { cnt++; sumh += (u64)h; sumg += mix(h); }
    }
    printf("nonsq count %llu sumh %llu sumg %llu\n", cnt, sumh, sumg);
    sort(v.begin(), v.end());
    map<int, u64> fh; map<int, u64> least; u64 ngr = 0, sqcoll = 0;
    FILE* fo = fopen((out + ".groups").c_str(), "w");
    map<int,u64> gh;
    for (size_t x = 0; x < v.size();) {
        size_t y = x; while (y < v.size() && (v[y] >> 1) == (v[x] >> 1)) y++;
        int f = y - x, ns = 0; for (size_t z = x; z < y; z++) ns += v[z] & 1;
        if (f - ns >= 2) sqcoll++;
        u64 h = v[x] >> 1;
        fh[f]++; if (h > 1 && !least.count(f)) least[f] = h;
        if (ns >= THR) { ngr++; gh[ns]++; fprintf(fo, "%llu %d %d\n", h, ns, f); }
        x = y;
    }
    fclose(fo);
    printf("groups with >= %d nonsq: %llu\n", THR, ngr);
    for (auto& kv : gh) printf("  nonsq-mult %d: %llu\n", kv.first, kv.second);
    printf("squarefree collisions: %llu\n", sqcoll);
    for (auto& kv : fh) printf("f=%d: %llu values, least n>1 = %llu\n", kv.first, kv.second, least[kv.first]);
}
