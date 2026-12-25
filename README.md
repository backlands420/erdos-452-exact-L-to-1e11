# Erdős Problem #452: the exact function L(x) for every x ≤ 10^11

**Problem.** Let L(x) be the largest length of a run of consecutive integers in [x, 2x] on which ω(n) > log log n at every n (ω = number of distinct prime factors, natural logarithms). Determine L(x). The Chinese remainder theorem gives L(x) ≥ (1+o(1)) log x/(log log x)^2; Erdős asked whether L(x) ≥ (log x)^k for every fixed k and all large x. Known upper bounds are of size x^{(1+o(1))/log log x} (Zenodo 24703514). A lower-bound improvement by a log log log x factor is claimed in friedrich-eibl/math (erdosproblemaday submission y7n933, pending). OEIS A400378 lists L(x) for x = 2..101.

**This repository does not solve the problem.** It gives L(x) exactly, for every integer 2 ≤ x ≤ 10^11 (10^9 times the OEIS range).

## Exact reduction

ln ln n crosses integers at e^e = 15.15…, e^{e^2} = 1618.18…, e^{e^3} = 528,491,311.485… and e^{e^4} ≈ 5.1·10^23. No integer comes close to these, so for n ≥ 2:

| n | condition ω(n) > ln ln n means |
|---|---|
| 2 … 15 | ω ≥ 1 (all good) |
| 16 … 1618 | ω ≥ 2 |
| 1619 … 528,491,311 | ω ≥ 3 |
| 528,491,312 … 5.1·10^23 | ω ≥ 4 |

## Results

`results/L_step_function_x_le_1e11.txt` gives L(x) for **every** integer 2 ≤ x ≤ 10^11 as 131 ranges on which L is constant. Its first 100 values agree with all of A400378. Highlights:

* **Maximum.** Over x ≤ 10^11 the maximum of L is **41**, for 153,119,034 ≤ x ≤ 354,847,412. It comes from the two longest good runs below 2·10^11, both of length 41, starting at 306,238,028 and 354,847,412, in the ω ≥ 3 regime.
* **The drop at e^{e^3}.** Once [x, 2x] lies above 528,491,311, four distinct primes are needed, and L falls from 29–41 to 14–15. From x = 528,490,864 on, L(x) ≥ 14; the minimum, 14, is attained exactly for 1,043,313,339 ≤ x ≤ 1,226,375,953.
* **Growth in the ω ≥ 4 regime.** L(x) = 15 (1.23·10^9 < x ≤ 3.10·10^9), 16–19 (to 9.19·10^9), 20 (to 4.80·10^10), 21 (to 6.77·10^10), and **23** for 67,660,308,393 ≤ x ≤ 10^11.
* **Record runs with all members ≥ 528,491,312** (first run of each new maximum length): 1,043,313,338 (15), 6,207,971,955 (16), 7,473,052,158 (19), 18,372,977,774 (20), 96,022,975,712 (21), **135,320,616,764 (23, the longest below 2·10^11)**. Records in the ω ≥ 3 regime are listed in `results/records.txt`.
* **Comparison with the bounds.** At x = 10^11, log x = 25.3 and log x/(log log x)^2 = 2.42, while L = 23. In this range L(x) is about 9–10 times the CRT main term and close to log x, with no sign yet of super-logarithmic growth. The step at e^{e^3} shows that L(x) is far from monotone: it resets each time ⌊ln ln n⌋ increases.
* `results/hist_1e7_2e11.txt`: the number of maximal good runs of each length 1…41 starting in [10^7+1, 2·10^11]. `results/runs_len_ge_20_le_2e11.txt.gz`: all 46,199 runs of length ≥ 20 up to 2·10^11.

## Method

Segmented sieve over n ≤ 2·10^11 + 64, by primes p ≤ √(2·10^11):
* a byte counts the distinct primes p ≤ √N dividing n;
* another byte accumulates ⌊4 log2 p⌋ for every prime power p^k dividing n;
* the leftover cofactor (1 or a single prime > √N) is detected exactly by a log-gap test. The undercount is at most Ω(n) ≤ 41, against a gap of more than 70.

A second mode divides exactly instead. It agrees on windows at 5.28·10^8, 10^10 and 10^12, and the sieve agrees with a Python reference on all n ≤ 3·10^6. Maximal good runs are stored (all of them below 10^7, those of length ≥ 9 above). L(x) ≥ v holds iff x lies in the union S_v of the intervals [max(⌈(s+v−1)/2⌉, v−1), e−v+1] over runs [s, e] with e−s+1 ≥ v. These unions have at most 5 pieces each, so L(x) = max{v : x ∈ S_v} is a step function with 131 pieces. Leaving out runs shorter than 9 above 10^7 is harmless, because L(x) ≥ 14 there. Runtime: about 20 minutes on 4 cores.

## Checks

* **OEIS:** all 100 terms of A400378 are reproduced.
* **Blind referee** (a second Claude instance that did not see our code):
  * it derived the thresholds independently (80-digit decimals);
  * it wrote its own segmented sieve (16-bit packing of distinct-prime count and log sum, OpenMP) and tested it against trial division on windows up to 2·10^11;
  * it recomputed the whole range;
  * it obtained **the same 131 ranges** (empty diff), the same records and the same histogram for all 41 lengths;
  * it also checked by brute force over every window for every x ≤ 3·10^5.
  * Its code and outputs are in `review/`.
* No human check. Computations done with Claude (Anthropic).

## Second session (independent recheck, 24–25 Dec 2026)

A separate session, on another machine, computed L(x) by brute force (trial division, every window) for every 2 ≤ x ≤ 6000: it matches the 131-piece step function exactly. It also checked by trial division that the two record runs of length 41 (from 306,238,028) and 23 (from 135,320,616,764) are good and maximal. It found the referee's step function and histogram (`review/out/`) identical to ours. It did not rerun the sieve to 2·10^11. The referee's compiled binary is not included; its source is in `review/src/`.
