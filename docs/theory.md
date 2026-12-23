# Theory

This note collects the mathematics behind the estimator: Bartlett's method and its statistics, the radix-4
decimation-in-frequency FFT, safe scaling, and why the choice **K = N** turns the accumulator of a safe-scaled
FFT into the Bartlett estimate itself.

Notation: $N = 4^S$ is the FFT (segment) length, $S = \log_4 N$ the number of radix-4 stages, $K$ the number
of averaged segments, $W_N = e^{-j2\pi/N}$, and samples are Q1.(W−1) numbers in $[-1, 1)$.

---

## 1. Bartlett's method

Given $L = KN$ samples, split them into $K$ non-overlapping segments $x_i[n] = x[iN+n]$, $n = 0 \dots N-1$.
The periodogram of segment $i$ and the Bartlett estimate are

```math
I_i[k] = \frac{1}{N}\Bigl|\sum_{n=0}^{N-1} x_i[n]\,W_N^{nk}\Bigr|^2 = \frac{1}{N}|X_i[k]|^2,
\qquad \hat P_B[k] = \frac{1}{K}\sum_{i=0}^{K-1} I_i[k] = \frac{1}{KN}\sum_{i=0}^{K-1}|X_i[k]|^2 .
```

**Units.** For a white process of variance $\sigma^2$, $`\mathrm E\{I_i[k]\} = \sigma^2`$ for every $k$, so
$\hat P_B$ is a two-sided PSD per bin in units of $|x|^2$. (The tests check this: white complex noise of variance
0.95²/2 gives a mean PSD within 2 % of that value.)

**Bias (leakage).** $`\mathrm E\{I_i[k]\}`$ is the true PSD convolved with the Fejér kernel
$\frac{1}{N}\bigl|\frac{\sin(\pi N f)}{\sin(\pi f)}\bigr|^2$ of the rectangular window. The main lobe is $2/N$
wide (resolution $\approx 1/N$), and the side lobes decay slowly (−13 dB first side lobe), so spectra with a large
dynamic range show a leakage floor. [Fig. 7](figures/fig07_psd_estimation.png) shows this for an AR(4) process. The floor is a property of the method:
the hardware model follows the double-precision estimate to within its quantisation error, leakage floor
included.

**Variance.** For Gaussian data and bins away from 0 and N/2, the periodograms of non-overlapping segments are
nearly independent with $`\mathrm{var}\{I_i[k]\} \approx P^2[k]`$. Averaging $K$ of them gives

```math
\mathrm{var}\{\hat P_B[k]\} \approx \frac{P^2[k]}{K}, \qquad
\frac{\mathrm{std}\{\hat P_B\}}{\mathrm{E}\{\hat P_B\}} \approx \frac{1}{\sqrt K}.
```

**The trade-off.** With a fixed record length $L$, a longer segment (larger $N$) improves resolution and a larger
$K = L/N$ reduces variance. The estimator studied here fixes $K = N$, so both improve together as $N$ grows, at the
cost of $N^2$ samples per estimate ([Fig. 9](figures/fig09_variance_resolution.png)).

| N = K | resolution 1/N | normalised std 1/√K | samples / estimate |
|---:|---:|---:|---:|
| 16 | 0.0625 | 0.25 | 256 |
| 64 | 0.0156 | 0.125 | 4 096 |
| 256 | 0.0039 | 0.0625 | 65 536 |
| 1024 | 0.00098 | 0.031 | 1 048 576 |

---

## 2. Radix-4 decimation in frequency

Write $`n = n_0 + (N/4)\,q`$ with $`q \in \{0,1,2,3\}`$ and $k = 4r + m$ with $`m \in \{0,1,2,3\}`$. Since
$W_N^{(N/4)qm} = (-j)^{qm}$ and $W_N^{4 n_0 r} = W_{N/4}^{n_0 r}$:

```math
X[4r+m] = \sum_{n_0=0}^{N/4-1}\Bigl[\underbrace{\sum_{q=0}^{3}(-j)^{qm}\,x[n_0 + qN/4]}_{\text{radix-4 butterfly, output } m}\Bigr]\,
W_N^{n_0 m}\; W_{N/4}^{n_0 r}.
```

One stage therefore consists of

1. $N/4$ **radix-4 butterflies** on $(x[n_0], x[n_0+N/4], x[n_0+N/2], x[n_0+3N/4])$:
   $X_0 = a+b+c+d$, $X_1 = a - jb - c + jd$, $X_2 = a - b + c - d$, $X_3 = a + jb - c - jd$;
2. **twiddle factors** $W_N^{n_0 m}$ on output $m$;
3. four independent DFTs of length $N/4$, one per $m$, whose outputs are the bins $k \equiv m \pmod 4$.

Applying this recursively for $S$ stages, stage $s$ works on $4^s$ sub-transforms of size $N_s = N/4^s$ with
butterfly span $D_s = N_s/4$. The twiddle of stage $s$, output $m$, butterfly index $n$ is
$W_{N_s}^{nm} = W_N^{n m 4^s}$, so **one N-entry table serves every multiplier**. The last stage works on size-4
transforms and needs no twiddles. Hence the $3(S-1)$ multipliers.

**Output order.** Stage $s$ contributes the base-4 digit of weight $4^s$ to $k$, while the in-place data position
receives it as the digit of weight $4^{S-1-s}$. After $S$ stages, $X[k]$ sits at position
$i = \mathrm{rev}_4(k)$, the base-4 digit reversal. The R4MDC emits position $i = 4\tau + q$ on lane $q$ in beat $\tau$,
so lane $q$ carries $`k = q\,N/4 + \mathrm{rev}_4^{(S-1)}(\tau)`$. The signal-flow graph for 16 points:

<p align="center"><img src="figures/fig05_sfg_16point_radix4_dif.svg" alt="Signal-flow graph of the 16-point radix-4 DIF FFT" width="75%"></p>

---

## 3. Safe scaling

A radix-4 butterfly can grow a component by a factor of up to 4: with inputs bounded by $A$ per component, outputs
are bounded by $4A$. Over $S$ stages an unscaled FFT grows by $4^S = N$ ($\log_2 N$ extra bits). **Safe
scaling** divides by the worst-case growth at every stage, here by dividing all four butterfly inputs by four:

```math
a' = \lfloor a/4 \rfloor, \dots \qquad\Longrightarrow\qquad
Y[k] = \frac{1}{4^S}\,X[k] + \varepsilon_k = \frac{X[k]}{N} + \varepsilon_k .
```

* No intermediate value can overflow. The proof, including the rounding details, is in
  [`fixed_point.md`](fixed_point.md#2-the-butterfly-cannot-overflow).
* The datapath keeps the input word length $W$ throughout: no bit growth, no guard bits, no block exponent.
* The price is signal-to-noise ratio. The signal loses 6 dB per stage relative to the LSB (12 dB of worst-case
  growth avoided, about 6 dB of RMS growth for random data), so the output SQNR drops by about 6 dB per radix-4 stage
  ([Fig. 8b](figures/fig08_word_length.png), [Fig. 10](figures/fig10_safe_scaling.png)).

The division by four is an arithmetic shift by two bits: wiring, no logic.

---

## 4. The K = N identity: Bartlett for free

The accumulator adds the squared magnitudes of the safe-scaled outputs of $K$ consecutive frames:

```math
A[k] = \sum_{i=0}^{K-1}|Y_i[k]|^2 = \frac{1}{N^2}\sum_{i=0}^{K-1}|X_i[k]|^2 = \frac{K}{N}\,\hat P_B[k].
```

With $K = N$:

```math
\boxed{\;A[k] = \frac{1}{KN}\sum_{i=0}^{K-1}|X_i[k]|^2 = \hat P_B[k]\;}
```

The safe-scaling factor $1/N^2$ is exactly the Bartlett normalisation $1/(KN)$. Neither a divider nor a rescaling
multiplier is needed after the accumulator; the paper describes this as obtaining the right PSD value without
multiplying back what the safe scaler divided. The only additions to the FFT engine are

* a **|·|² unit**, $Y_r^2 + Y_i^2$, and
* an **accumulator** of $N$ words (here four banks of $N/4$, one per R4MDC lane).

For $K \ne N$ with both powers of two, the estimate is $A[k]\cdot N/K$, a constant shift. The Python model
(`bartlett_psd_float(x, n, k)`) explores other $K$ in floating point. The hardware implements the paper's
operating point $K = N$.

**Word length of the result.** $|Y|^2$ of two W-bit components fits in $2W$ unsigned bits, and the sum of $N$ of
them in $2W + \log_2 N$ bits. With $Y$ in Q1.(W−1), $|Y|^2$ and $A$ have $2W-2$ fractional bits:

```math
\hat P_B[k] = A_{\text{int}}[k] \cdot 2^{-(2W-2)} .
```

---

## 5. Further reading

* M. S. Bartlett, "Periodogram analysis and continuous spectra", *Biometrika*, 1950.
* P. D. Welch, "The use of fast Fourier transform for the estimation of power spectra", *IEEE Trans. Audio
  Electroacoustics*, 1967.
* E. E. Swartzlander, W. K. W. Young, S. J. Joseph, "A radix 4 delay commutator for fast Fourier transform processor
  implementation", *IEEE J. Solid-State Circuits*, 1984.
* S. He, M. Torkelson, "A new approach to pipeline FFT processors", *Proc. IPPS*, 1996.
* M. Garrido, "A survey on pipelined FFT hardware architectures", *J. Signal Processing Systems*, 2022.
