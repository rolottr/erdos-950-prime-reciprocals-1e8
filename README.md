# Erdős Problem #950 — Exact Integer Convolution Census of $f(n) = \sum_{p < n} \frac{1}{n - p}$ through $N = 10^8$

A dual-verified exact computational partial result for [Erdős Problem #950](https://www.erdosproblems.com/950) through $N = 10^8$ ($100{,}000{,}000$), independently confirming **David Balsa's 25 December 2026 EPAD submission** through $5 \times 10^7$ (with maximum at $n = 8{,}573{,}450$) and the EPAD working report (`/report/950`, $N = 2 \times 10^6$), and extending the verified frontier by **2×** into the new range $(5 \times 10^7, 10^8]$. Both asymptotic questions ($\liminf f(n) = 1$ and $\limsup f(n) = \infty$) remain open.

## Exact Integer Interval Methodology

For $Q = 10^{12}$ and every integer $3 \le n \le N$, we compute the exact integer convolution:

$$L(n) = \sum_{p < n} \left\lfloor \frac{Q}{n - p} \right\rfloor, \qquad U(n) = L(n) + \pi(n - 1),$$

which rigorously brackets the true value $Q \cdot f(n)$ in the half-open interval $[L(n), U(n))$ with zero floating-point rounding error. At every checkpoint $X \in \{10^4, 10^5, 10^6, 2\cdot 10^6, 10^7, 2\cdot 10^7, 5\cdot 10^7, 10^8\}$, both the global minimum and global maximum are certified **strictly unique** by exact integer interval separation ($U(n_{\min}) < L(n_{\text{2nd min}})$ and $U(n_{\text{2nd max}}) < L(n_{\max})$).

## Key Findings through $N = 10^8$

- **Independent confirmation through $N = 5 \times 10^7$ (`/report/950` and David Balsa, 25 Dec 2026):**
  - At $N = 2 \times 10^6$ (`/report/950`): $\min_{3 \le n \le 2\cdot 10^6} f(n)$ uniquely at $n = 223$ ($L(223) = 601{,}780{,}537{,}782$, $\pi(222) = 47$, $f(223) \approx 0.6017805378$) and $\max_{3 \le n \le 2\cdot 10^6} f(n)$ uniquely at $n = 1{,}954{,}370$ ($L = 2{,}568{,}366{,}752{,}345$, $\pi = 145{,}809$, $f \approx 2.5683668$).
  - Through $N = 5 \times 10^7$ (**David Balsa's 25 December 2026 EPAD submission**): independently confirms the maximum at $n = 8{,}573{,}450$ ($L = 2{,}631{,}519{,}573{,}142$, $\pi = 575{,}770$, $f \approx 2.6315199$) and the intermediate maxima at $3{,}586{,}910$ and $6{,}561{,}020$.
- **Global minimum through $N = 10^8$:**
  - Uniquely $n = 223$ across all $3 \le n \le 10^8$; second minimum uniquely $n = 1{,}361$ ($L = 602{,}053{,}939{,}108$, $\pi(1360) = 217$); minimum for $n \ge 10^6$ is $n = 1{,}349{,}651$ ($L = 650{,}078{,}886{,}128$).
- **Two new strict global maximum records above $5 \times 10^7$** *(only the range and records above $5 \times 10^7$ are new; entries with $n \le 5 \times 10^7$ are independent confirmations of `/report/950` and David Balsa's 25 December submission)*:

| $n$ | Exact $L(n) = \sum_{p<n}\lfloor 10^{12}/(n-p)\rfloor$ | $\pi(n-1)$ | $f(n)$ | Status |
| ---: | ---: | ---: | ---: | --- |
| `1,954,370` | `2,568,366,752,345` | `145,809` | `2.5683668` | Independent confirmation ($\le 2 \times 10^6$, `/report/950`) |
| `3,586,910` | `2,620,028,931,784` | `255,862` | `2.6200291` | Independent confirmation ($\le 5 \times 10^7$, David Balsa) |
| `6,561,020` | `2,628,361,633,971` | `448,669` | `2.6283619` | Independent confirmation ($\le 5 \times 10^7$, David Balsa) |
| `8,573,450` | `2,631,519,573,142` | `575,770` | `2.6315199` | Independent confirmation ($\le 5 \times 10^7$, David Balsa) |
| **`51,448,394`** | `2,634,877,493,828` | `3,082,741` | `2.6348790` | **New record ($> 5 \times 10^7$)** |
| **`97,921,940`** | `2,646,006,665,612` | `5,648,785` | `2.6460095` | **New record ($> 5 \times 10^7$)** |

- **Empirical variance decay** ($V(X) = \frac{1}{X}\sum_{n\le X} (f(n)-1)^2$): decreases monotonically from `0.136797` ($10^4$) $\to$ `0.098334` ($2\cdot 10^6$) $\to$ `0.080165` ($10^8$).

## Dual Independent Verification

Two completely independent C++20 block overlap-add NTT convolution engines (distinct 62-bit NTT primes, distinct modular arithmetic, distinct block sizes) agree bit-for-bit on all $10^8$ exact values $L(n)$ (`FNV-1a HASH = 6b26b40c67748070`):

| Engine | NTT Prime $P$ | Modular Arithmetic | Block Size $2^B$ | Runtime (2 cores) | Exact Hash |
| --- | ---: | --- | ---: | ---: | --- |
| `engine_a.cpp` | `29 * 2^57 + 1 = 4179340454199820289` | 64-bit Montgomery | `2^22` | `38.375 s` | `6b26b40c67748070` |
| `engine_b.cpp` | `27 * 2^56 + 1 = 1945555039024054273` | Plain `__uint128_t` `%` | `2^21` | `62.106 s` | `6b26b40c67748070` |

## Quick Verification (< 1 s, Python stdlib only)

```sh
python3 verify.py
python3 verify.py --self-test
```

To reproduce the full $N = 10^8$ dual-engine run:

```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b
./engine_a 100000000 22
./engine_b 100000000 21
```

## Credits

- **David Balsa (25 December 2026 EPAD submission)**: Previously reached $N = 5 \times 10^7$ with the global maximum at $n = 8{,}573{,}450$; our census through $5 \times 10^7$ independently confirms that range, and only the range and records above $5 \times 10^7$ ($n = 51{,}448{,}394$ and $n = 97{,}921{,}940$) are new.
- **EPAD Working Report (`/report/950`)**: Established the exact integer convolution framework and baseline values through $N = 2 \times 10^6$.
