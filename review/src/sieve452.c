// Independent referee sieve for Erdos #452 "good" numbers.
// good(n) <=> omega(n) >= k(n), k(n)=3 for n<=528491311, 4 for 528491312<=n<5.1e23 (we only use n>=1e7).
// omega computed by segmented sieve over all prime powers q=p^j <= limit, p <= PMAX=450000.
// Per n we accumulate  val = 4096*#{p<=PMAX : p|n} + sum_{p^j | n} lp(p),  lp(p)=floor(64*log2 p).
// Leftover r = n / prod_{p<=PMAX} p^{v_p(n)} is 1 or a prime > PMAX (since n < 450001^2).
// r>1 detected by (val&4095) < floor(64 log2 lo) - 576 ; rigorous margin argument in report.
//
// usage: sieve452 run  A B T NCHUNK outfile   -> chunk records (binary-free text)
//        sieve452 dump A B                    -> prints "n omega" for n in [A,B)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#define PMAX 450000ULL
#define SEG (1u<<19)
#define BMAX 202500000000ULL   /* 450000^2 */
#define TH3 528491312ULL       /* first n with lnln n > 3 */

typedef struct { uint64_t q; uint16_t add; } PP;
static PP *pp; static int npp;

static void init_pp(uint64_t B) {
    char *comp = calloc(PMAX + 1, 1);
    pp = malloc(sizeof(PP) * 200000); npp = 0;
    for (uint64_t i = 2; i <= PMAX; i++) if (!comp[i]) {
        for (uint64_t j = i * i; j <= PMAX; j += i) comp[j] = 1;
        uint16_t lp = (uint16_t)floor(64.0 * log2((double)i));
        uint64_t q = i; int e = 1;
        while (q < B) {
            pp[npp].q = q; pp[npp].add = (e == 1) ? (uint16_t)(4096 + lp) : lp; npp++;
            if (q > B / i) break;
            q *= i; e++;
        }
    }
    free(comp);
}

// compute omega for n in [s, s+len) into om[]; nxt holds next multiples
static void segment(uint64_t s, uint32_t len, uint64_t *nxt, uint16_t *val, uint8_t *om) {
    memset(val, 0, sizeof(uint16_t) * len);
    uint64_t end = s + len;
    for (int i = 0; i < npp; i++) {
        uint64_t m = nxt[i];
        if (m >= end) continue;
        uint64_t q = pp[i].q; uint16_t a = pp[i].add;
        for (; m < end; m += q) val[m - s] += a;
        nxt[i] = m;
    }
    int thr = (int)floor(64.0 * log2((double)s)) - 576;
    for (uint32_t i = 0; i < len; i++) {
        uint16_t v = val[i];
        om[i] = (uint8_t)((v >> 12) + (((int)(v & 4095)) < thr ? 1 : 0));
    }
}

typedef struct { uint64_t lo, hi, prefix, suffix; int allgood; uint64_t hist[64]; uint64_t nruns, cap; uint64_t *rs; uint8_t *rl; } Chunk;

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    uint64_t A = strtoull(argv[2], 0, 10), B = strtoull(argv[3], 0, 10);
    if (A < 10000000ULL || B > BMAX || B <= A) { fprintf(stderr, "range\n"); return 1; }
    init_pp(B);
    if (!strcmp(argv[1], "dump")) {
        uint64_t *nxt = malloc(8 * npp); uint16_t *val = malloc(2 * SEG); uint8_t *om = malloc(SEG);
        for (int i = 0; i < npp; i++) { uint64_t q = pp[i].q; nxt[i] = (A + q - 1) / q * q; }
        for (uint64_t s = A; s < B; s += SEG) {
            uint32_t len = (B - s < SEG) ? (uint32_t)(B - s) : SEG;
            segment(s, len, nxt, val, om);
            for (uint32_t i = 0; i < len; i++) printf("%llu %d\n", (unsigned long long)(s + i), om[i]);
        }
        return 0;
    }
    int T = atoi(argv[4]); int NCH = atoi(argv[5]); const char *outf = argv[6];
    Chunk *ch = calloc(NCH, sizeof(Chunk));
    uint64_t span = (B - A + NCH - 1) / NCH;
    for (int c = 0; c < NCH; c++) { ch[c].lo = A + span * c; ch[c].hi = ch[c].lo + span; if (ch[c].hi > B) ch[c].hi = B; if (ch[c].lo > B) ch[c].lo = B; }
    #pragma omp parallel
    {
        uint64_t *nxt = malloc(8 * npp); uint16_t *val = malloc(2 * SEG); uint8_t *om = malloc(SEG);
        #pragma omp for schedule(dynamic,1)
        for (int c = 0; c < NCH; c++) {
            Chunk *C = &ch[c];
            C->cap = 1024; C->rs = malloc(8 * C->cap); C->rl = malloc(C->cap);
            if (C->lo >= C->hi) { C->allgood = 1; continue; }
            for (int i = 0; i < npp; i++) { uint64_t q = pp[i].q; nxt[i] = (C->lo + q - 1) / q * q; }
            int inpre = 1; uint64_t pre = 0, rlen = 0, rst = 0;
            for (uint64_t s = C->lo; s < C->hi; s += SEG) {
                uint32_t len = (C->hi - s < SEG) ? (uint32_t)(C->hi - s) : SEG;
                segment(s, len, nxt, val, om);
                for (uint32_t i = 0; i < len; i++) {
                    uint64_t n = s + i;
                    int k = (n < TH3) ? 3 : 4;
                    if (om[i] >= k) {
                        if (inpre) pre++; else { if (rlen == 0) rst = n; rlen++; }
                    } else {
                        if (inpre) inpre = 0;
                        else if (rlen) {
                            C->hist[rlen < 63 ? rlen : 63]++;
                            if ((int)rlen >= T) {
                                if (C->nruns == C->cap) { C->cap *= 2; C->rs = realloc(C->rs, 8 * C->cap); C->rl = realloc(C->rl, C->cap); }
                                C->rs[C->nruns] = rst; C->rl[C->nruns] = (uint8_t)(rlen < 255 ? rlen : 255); C->nruns++;
                            }
                            rlen = 0;
                        }
                    }
                }
            }
            if (inpre) { C->allgood = 1; C->prefix = C->suffix = C->hi - C->lo; }
            else { C->prefix = pre; C->suffix = rlen; }
        }
    }
    FILE *f = fopen(outf, "w");
    for (int c = 0; c < NCH; c++) {
        Chunk *C = &ch[c];
        fprintf(f, "C %llu %llu %d %llu %llu\n", (unsigned long long)C->lo, (unsigned long long)C->hi, C->allgood,
                (unsigned long long)C->prefix, (unsigned long long)C->suffix);
        fprintf(f, "H");
        for (int i = 0; i < 64; i++) fprintf(f, " %llu", (unsigned long long)C->hist[i]);
        fprintf(f, "\n");
        for (uint64_t r = 0; r < C->nruns; r++) fprintf(f, "R %llu %d\n", (unsigned long long)C->rs[r], C->rl[r]);
    }
    fclose(f);
    return 0;
}
