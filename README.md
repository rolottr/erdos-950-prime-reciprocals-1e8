# Erdős Problem #950 — Exact Integer Convolution Census of $f(n) = \sum_{p < n} \frac{1}{n - p}$ through $N = 10^8$

A dual-verified exact computational partial result for [Erdős Problem #950](https://www.erdosproblems.com/950), extending the EPAD working report (`/report/950`, $N = 2 \times 10^6$) by a factor of **50×** to $N = 10^8$ ($100{,}000{,}000$). Both asymptotic questions ($\liminf f(n) = 1$ and $\limsup f(n) = \infty$) remain open.

## Exact Integer Interval Methodology

For $Q = 10^{12}$ and every integer $3 \le n \le N$, we compute the exact integer convolution:

$$L(n) = \sum_{p < n} \left\lfloor \frac{Q}{n - p} \right\rfloor, \qquad U(n) = L(n) + \pi(n - 1),$$

which rigorously brackets the true value $Q \cdot f(n)$ in the half-open interval $[L(n), U(n))$ with zero floating-point rounding error. At every checkpoint $X \in \{10^4, 10^5, 10^6, 2\cdot 10^6, 10^7, 2\cdot 10^7, 5\cdot 10^7, 10^8\}$, both the global minimum and global maximum are certified **strictly unique** by exact integer interval separation ($U(n_{\min}) < L(n_{\text{2nd min}})$ and $U(n_{\text{2nd max}}) < L(n_{\max})$).

## Key Findings through $N = 10^8$

- **Exact baseline match at $N = 2 \times 10^6$ (`/report/950`):**
  - $\min_{3 \le n \le 2\cdot 10^6} f(n)$ uniquely at $n = 223$: $L(223) = 601{,}780{,}537{,}782$, $\pi(222) = 47$ ($f(223) \approx 0.6017805378$).
  - $\max_{3 \le n \le 2\cdot 10^6} f(n)$ uniquely at $n = 1{,}954{,}370$: $L = 2{,}568{,}366{,}752{,}345$, $\pi = 145{,}809$ ($f \approx 2.5683668$).
- **Global minimum through $N = 10^8$:**
  - Uniquely $n = 223$ across all $3 \le n \le 10^8$; second minimum uniquely $n = 1{,}361$ ($L = 602{,}053{,}939{,}108$, $\pi(1360) = 217$); minimum for $n \ge 10^6$ is $n = 1{,}349{,}651$ ($L = 650{,}078{,}886{,}128$).
- **Five brand-new strict global maximum records above $2 \times 10^6$:**

| $n$ | Exact $L(n) = \sum_{p<n}\lfloor 10^{12}/(n-p)\rfloor$ | $\pi(n-1)$ | $f(n)$ |
| ---: | ---: | ---: | ---: |
| `1,954,370` *(baseline)* | `2,568,366,752,345` | `145,809` | `2.5683668` |
| **`3,586,910`** *(new)* | `2,620,028,931,784` | `255,862` | `2.6200291` |
| **`6,561,020`** *(new)* | `2,628,361,633,971` | `448,669` | `2.6283619` |
| **`8,573,450`** *(new)* | `2,631,519,573,142` | `575,770` | `2.6315199` |
| **`51,448,394`** *(new)* | `2,634,877,493,828` | `3,082,741` | `2.6348790` |
| **`97,921,940`** *(new)* | `2,646,006,665,612` | `5,648,785` | `2.6460095` |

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

- **EPAD Working Report (`/report/950`)**: Established the exact integer convolution framework and baseline values through $N = 2 \times 10^6$.
