# Clifford-Only Quantum Reed–Solomon Codes with Tornado Concatenation

**Team Quantum LeBronics · BWSI Quantum Software Final Project**

**Status:** Implementation complete; results reproduce the reference paper. 
**Code deadline:** 2026-07-30 (Thursday) · **Video deadline:** 2026-07-31 (Friday) · **Repository:** [ GitHub URL: https://github.com/BWSI-Quantum-Software-2026/reed_solomon ] · **Video:** [TBD]

This project is a from-scratch reimplementation of the construction and error model in *Clifford-Only Quantum Reed–Solomon Codes and a Tornado Concatenation for Biased-Noise Cat Qubits* (arXiv:2607.13105). No source from the authors' repository was used; every matrix, decoder, and simulation in this repository was rebuilt from the paper's text and equations.

The premise is that dissipative cat qubits suppress one Pauli error channel so strongly that only the conjugate bit-flip channel matters in practice. Under that assumption a code needs to protect against a single error type, which means any classical linear code can be promoted to a Clifford stabilizer code, and the whole problem collapses to a classical decoding problem. Starting from the $[7, 3, 5]$ Reed–Solomon code over $\mathrm{GF}(8)$ and expanding each field symbol into three bits gives the $[21, 9, 6]$ binary code, realized as the $[[21, 9, d_X = 6, d_Z = 1]]$ bit-flip code whose stabilizers are all products of $Z$ operators. Wrapping every position of that code in an inner distance-3 repetition code yields the $[[63, 9, 18]]$ Tornado code.

**Scope note:** This is a code-capacity demonstration, not a circuit-level fault-tolerance claim. Errors are applied once to the data qubits, syndrome extraction is noiseless, and there are no repeated syndrome rounds, no gate noise, and no measurement noise. The residual phase-flip channel of real cat qubits ($d_Z = 1$) is not modeled dynamically.

---

## Research questions

### Main question

Does an independent from-scratch implementation of the Clifford-only $[[21, 9, 6]]$ Reed–Solomon code and the $[[63, 9, 18]]$ Tornado concatenation reproduce the paper's reported logical error rates, and does the Tornado logical error rate scale as $p_L \propto p^6$ at low physical bit-flip rate $p$?

### Secondary question

Does a Stim circuit built from real qubits give the same logical error rates as the classical bit-level Monte Carlo, as the biased-noise argument predicts it should?

---

## Tasks Checklist

- [x] Paper selected, error model and code parameters understood
- [x] $\mathrm{GF}(8)$ arithmetic engine implemented and verified against Appendix C
- [x] Symbol generator $G_{\mathrm{sym}}$ matches paper equation (6)
- [x] Binary expansion, systematic form, and parity-check matrix constructed
- [x] Minimum distance verified as $d = 6$ by exhaustive enumeration of all 511 nonzero codewords
- [x] Syndrome lookup decoder built (1359 distinct syndromes, weights 0–3)
- [x] Inner repetition code and majority-vote decoder implemented
- [x] Two-stage Tornado decoder implemented
- [x] Monte Carlo harness with $1\sigma$ Poisson error bars
- [x] 17-test verification suite passing
- [x] Table 1, Table 2, and Figure 3 reproduced
- [x] Stim circuit path implemented and cross-checked against the classical path
- [x] Final video submitted
- [ ] Repository documentation and license finalized

---

## Code parameters

| Code | Parameters | Rate $k/n$ | Overhead $n/k$ | Scaling |
|---|---|---|---|---|
| Repetition | $[[3, 1, d_X = 3, d_Z = 1]]$ | 0.33 | 3 | $p_L \propto p^2$ |
| Reed–Solomon | $[[21, 9, d_X = 6, d_Z = 1]]$ | 0.43 | 2.3 | $p_L \propto p^3$ |
| Tornado | $[[63, 9, d_X = 18, d_Z = 1]]$ | 0.14 | 7 | $p_L \propto p^6$ |

The Tornado code is the interesting case at fixed distance. A pure repetition code reaching distance 18 needs 18 physical qubits per logical qubit, a rate of about 0.056. Tornado reaches distance-18 $X$-protection at rate $1/7 \approx 0.143$, roughly $2.6\times$ better encoding rate. That is the practical payoff of folding a high-rate algebraic outer code into the concatenation.

### Error model

1. Prepare the logical state $|0_L\rangle$ via the CNOT encoder read off the parity matrix $P$.
2. Hit each data qubit with an independent $X$ error with probability $p$.
3. Extract syndromes noiselessly.
4. Decode and compare the recovered 9 logical bits against the input message.

Any disagreement in the 9 decoded bits counts as one logical failure.

---

## Mathematical model

### Field arithmetic

$\mathrm{GF}(8)$ is represented with the primitive polynomial

$$x^3 + x + 1$$

so each element is a 3-bit string of polynomial coefficients. Addition is bitwise XOR. Multiplication is shift-and-reduce: shift left by one bit to multiply by $x$, and whenever the degree reaches 3, XOR in the primitive polynomial to apply $x^3 = x + 1$.

The element $\alpha = 2$ (the polynomial $x$) is primitive, and its powers generate every nonzero element:

$$(\alpha^0, \dots, \alpha^6) = (1, 2, 4, 3, 6, 7, 5)$$

These seven values are the evaluation points of the Reed–Solomon code.

### Code construction

The pipeline runs in five stages:

| Stage | Object | Shape | Field |
|---|---|---|---|
| 1 | $G_{\mathrm{sym}}$ — symbol generator | $3 \times 7$ | $\mathrm{GF}(8)$ |
| 2 | $G_{\mathrm{bin}}$ — binary expansion | $9 \times 21$ | $\mathrm{GF}(2)$ |
| 3 | $G_s = [\,I_9 \mid P\,]$ — systematic form | $9 \times 21$ | $\mathrm{GF}(2)$ |
| 4 | $H = [\,P^{T} \mid I_{12}\,]$ — parity check | $12 \times 21$ | $\mathrm{GF}(2)$ |
| 5 | Minimum distance verification | — | — |

The symbol generator encodes the message $(m_0, m_1, m_2)$ by evaluating $m(y) = m_0 + m_1 y + m_2 y^2$ at the seven evaluation points:

$$G_{\mathrm{sym}}[i][j] = \alpha^{i \cdot j}, \qquad i = 0, 1, 2, \quad j = 0, \dots, 6$$

Binary expansion replaces each $\mathrm{GF}(8)$ entry with the $3 \times 3$ binary matrix of the linear map "multiply by $a$" over $\mathrm{GF}(2)^3$, computed by evaluating $a \cdot e_j$ for the basis $e_0 = 1$, $e_1 = x$, $e_2 = x^2$ and taking each 3-bit product as a column. This is necessary because quantum hardware acts on individual qubits, not on $\mathrm{GF}(8)$ symbols.

Gaussian elimination over $\mathrm{GF}(2)$, with column permutations tracked, produces the systematic form. The parity-check matrix follows directly, and the defining relation

$$H \cdot G_s^{T} = 0 \pmod 2$$

is verified explicitly. Minimum distance is found by brute force over all $2^9 - 1 = 511$ nonzero messages, confirming $d = 6$ and therefore correction of up to $t = \lfloor (6-1)/2 \rfloor = 2$ bit errors.

### Decoding

Syndrome extraction is

$$\sigma = H e^{T} \pmod 2$$

giving a 12-bit vector. The decoder precomputes a table mapping every syndrome to its minimum-weight error pattern by iterating over error patterns of increasing Hamming weight (0, then 1, then 2, then 3) and keeping the first pattern found for each syndrome. This is the maximum-likelihood assumption under an independent bit-flip channel. The table has **1359 distinct entries**. Correction is $\hat{c} = r \oplus e$, since subtraction and addition coincide in $\mathrm{GF}(2)$.

Weight-3 patterns are stored but not guaranteed correctable — the distance is only 6, so correction is guaranteed only up to weight 2.

### Tornado concatenation

Each of the 21 outer-code bits is replicated three times, giving 63 physical qubits. Decoding runs in two stages: majority vote within each block of three, recovering 21 effective bits, then the outer syndrome lookup on those 21 bits. The first 9 corrected bits are the logical message.

The dominant Tornado failure path explains the $p^6$ exponent: a block survives one flip, so failure requires 2 flips within the same block (probability $\propto p^2$) in each of 3 different blocks, giving $(p^2)^3 = p^6$. The paper's equation (15) prefactor counts these:

$$\binom{21}{3} \times 3^3 = 1330 \times 27 = 35910 \approx 3.6 \times 10^4$$

---

## Implementation

### Classical path

| Module | Responsibility |
|---|---|
| `src/gf8.py` | $\mathrm{GF}(8)$ addition, multiplication, power table, exponentiation |
| `src/rs_code.py` | $G_{\mathrm{sym}}$, binary expansion, Gaussian elimination, $P$, $H$, distance |
| `src/decoder.py` | Syndrome computation, lookup table, RS decode, majority vote, Tornado decode |
| `src/tornado_circuit.py` | Bit expansion $21 \rightarrow 63$, bit-flip noise, single-shot runner |
| `main.py` | Verification suite, Monte Carlo sweep, Tables 1 and 2, scaling analysis, Figure 3 |
| `simulate.py` | Standalone Tornado Monte Carlo sweep |

### Quantum path

| Module | Responsibility |
|---|---|
| `src/rs_circuit.py` | Stim circuit: reset, message encoding, CNOT parity encoder read off $P$, `X_ERROR(p)` |
| `quantum_main.py` | Compiles the sampler, samples, runs inner then outer decoding, reports $p_L$ |

The encoder is read straight off the parity matrix: for every entry $P[i][j] = 1$, apply CNOT from message qubit $i$ to parity qubit $9 + j$. In the Tornado-expanded circuit each logical position occupies a block of three physical qubits, so each CNOT is applied across the three copies of the target block. Noise is injected with Stim's `X_ERROR` channel on all 63 qubits, and all 63 are measured in the $Z$ basis.

| Operation | Stim instruction |
|---|---|
| Reset all qubits | `R` on `range(63)` |
| Message bit set | `X` on the block `3i, 3i+1, 3i+2` |
| Parity encoding | `CX` from `3i` to the block of `3(j+9)` |
| Bit-flip noise | `X_ERROR(p)` on each of 63 qubits |
| Readout | `M` on `range(63)` |

Because the construction is Clifford-only, the entire circuit is efficiently simulable — the point of dropping the non-Clifford quantum Fourier transform that Grassl–Beth quantum RS codes require.

---

## Verification

The suite in `main.py` runs 17 tests before any simulation is allowed to start. If any test fails, the simulation is skipped and the process exits nonzero.

| # | Test | Check |
|---|---|---|
| 1 | $\mathrm{GF}(8)$ power table | Equals $(1, 2, 4, 3, 6, 7, 5)$ |
| 2 | $\mathrm{GF}(8)$ arithmetic | Appendix C worked examples |
| 3 | $G_{\mathrm{sym}}$ | Matches paper equation (6) |
| 4 | Matrix dimensions | $G_{\mathrm{bin}}$, $G_s$, $P$, $H$ shapes |
| 5 | Systematic form | Left block of $G_s$ is $I_9$ |
| 6 | Parity-check identity | $H G_s^{T} = 0 \pmod 2$ |
| 7 | Minimum distance | $d = 6$ |
| 8 | Stabilizer commutativity | All $Z$-type, trivially commuting |
| 9 | Lookup table size | 1359 distinct syndromes |
| 10 | Logical zero | $|0_L\rangle$ has zero syndrome |
| 11 | All codewords | All 512 codewords have zero syndrome |
| 12 | Weight-1 errors | All 21 corrected |
| 13 | Weight-2 errors | All 210 corrected |
| 14 | Noise injection rate | Mean flips $\approx 21p$ within tolerance 0.2 |
| 15 | Tornado round trip | Encode, replicate, decode with no noise |
| 16 | $P$ vs equation (16) | Informational only, not a pass/fail gate |
| 17 | Repetition formula | $3p^2 - 2p^3 = 0.028$ at $p = 0.1$ |

**On test 16:** the parity matrix produced here is not bit-identical to the paper's equation (16). This is expected and not a failure. Gaussian elimination produces different but equally valid systematic forms depending on pivot order and column permutation. What matters is that the code parameters come out as $[21, 9, 6]$, and they do. The test is reported but deliberately excluded from the pass/fail aggregate.

---

## Experiments

| Experiment | Codes | Sweep | Purpose |
|---|---|---|---|
| Monte Carlo sweep | Repetition, RS, Tornado | 17 values of $p$ | Reproduce Figure 3 |
| Table 1 comparison | All three | $p \in \{0.036,\, 0.06,\, 0.1\}$ | Match the paper's reported rates |
| Table 2 resources | All three | — | Rate and overhead comparison |
| Slope fit | RS, Tornado | $p \in [0.01, 0.06]$, $p \in [0.03, 0.06]$ | Confirm $p^3$ and $p^6$ exponents |
| Crossover | RS vs repetition | Full sweep | Locate the RS-beats-repetition threshold |
| Quantum cross-check | Tornado | $p \in \{0.036,\, 0.06,\, 0.1\}$ | Stim circuit vs classical bit model |

**Settings:**

- $p$ values: 15 points logarithmically spaced over $[10^{-3}, 10^{-1}]$, plus the three exact Table 1 values, deduplicated and sorted — 17 points total
- Shots: 100,000 per point
- Seed: 2000 for the main sweep, 42 for the noise-rate test
- Repetition code: evaluated with the exact formula $3p^2 - 2p^3$ rather than by Monte Carlo, matching the paper's methodology
- RS and Tornado: Monte Carlo with $1\sigma$ Poisson error bars, $\sqrt{p_L(1 - p_L)/N}$
- Runtime: roughly 18–21 seconds per $p$ value

---

## Metrics

The principal metric is the logical error rate

$$p_L = \frac{N_{\text{failures}}}{N_{\text{shots}}}$$

reported per code per $p$ value, with $1\sigma$ Poisson uncertainty. Secondary outputs are the least-squares slope of $\log p_L$ against $\log p$ over a fixed window, the RS-versus-repetition crossover point by linear interpolation on the log-log scale, and the resource figures in Table 2.

At low $p$, both RS and Tornado record zero failures in 100,000 shots. These points are reported as upper bounds of $1/N$ rather than as zero — the measurement floor of the shot count, not a claim of perfection.

---

## Results

### Table 1 — logical error rate against the paper

| Code | $p = 0.036$ | $p = 0.06$ | $p = 0.1$ |
|---|---|---|---|
| Repetition (ours) | $3.79 \times 10^{-3}$ | $1.04 \times 10^{-2}$ | $2.80 \times 10^{-2}$ |
| Repetition (paper) | $3.8 \times 10^{-3}$ | $1.0 \times 10^{-2}$ | $2.8 \times 10^{-2}$ |
| Reed–Solomon (ours) | $1.16 \times 10^{-2}$ | $4.96 \times 10^{-2}$ | $1.82 \times 10^{-1}$ |
| Reed–Solomon (paper) | $1.1 \times 10^{-2}$ | $4.8 \times 10^{-2}$ | $1.8 \times 10^{-1}$ |
| Tornado (ours) | $1.00 \times 10^{-5}$ | $2.30 \times 10^{-4}$ | $5.31 \times 10^{-3}$ |
| Tornado (paper) | $1.1 \times 10^{-5}$ | $2.7 \times 10^{-4}$ | $5.3 \times 10^{-3}$ |

Every value lands within Monte Carlo noise of the reference, from 100,000 shots against the paper's 8 million.

### Gain factors

| Comparison | $p = 0.036$ | $p = 0.1$ |
|---|---|---|
| Tornado vs repetition | $379\times$ | $5\times$ |
| Tornado vs RS alone | $1162\times$ | $34\times$ |

The advantage compounds as hardware improves. The gain shrinks at high $p$ because the inner repetition blocks start taking two flips often enough to matter.

### Scaling

| Quantity | Measured | Expected |
|---|---|---|
| RS slope, $p \in [0.01, 0.06]$ | 3.08 | 3 |
| Tornado slope, $p \in [0.03, 0.06]$ | 5.62 | 6 (paper: 6.3 at 8M shots) |
| RS vs repetition crossover | $p \approx 0.0142$ | $p \approx 0.013$ |
| Equation (15) prefactor | 35910 | $\approx 3.6 \times 10^4$ |

The RS slope of 3.08 confirms the failure mechanism: the code corrects two errors, so three simultaneous flips is the smallest fatal event, and the probability of exactly three goes as $p^3$. The Tornado slope of 5.62 sits below the predicted 6 because at 100,000 shots only a handful of failures are being counted in the fit window; it converges upward with more samples. Tornado errors first become visible around $p \approx 0.027$, which is where there is finally enough noise to overwhelm both layers.

An exponent of 6 means halving the physical error rate cuts the logical error rate by $2^6 = 64\times$.

### Quantum cross-check

The Stim circuit gives logical error rates effectively identical to the classical bit-level model at the same $p$ values. This is the expected outcome and is worth stating plainly: under a purely biased $X$-noise assumption with noiseless syndrome extraction, simulating with qubits buys no additional physics over simulating with bits. The Stim path exists to demonstrate that the construction really is Clifford-only and efficiently simulable, not to produce a different number.

---

## Repository structure

```
Reed-solomon/
|
|-- README.md
|-- main.py
|-- quantum_main.py
|-- simulate.py
|-- requirements.txt              
|-- figure3.png                   
|-- .gitignore                    
|
|-- src/
|   |-- __init__.py               
|   |-- gf8.py
|   |-- rs_code.py
|   |-- decoder.py
|   |-- tornado_circuit.py
|   |-- rs_circuit.py
```

| File | Purpose |
|---|---|
| `main.py` | Full pipeline: build code, build lookup, run 17 tests, Monte Carlo sweep, tables, scaling analysis, Figure 3 |
| `quantum_main.py` | Stim circuit sampling and decoding at the three Table 1 error rates |
| `simulate.py` | Standalone Tornado-only Monte Carlo sweep |
| `src/gf8.py` | $\mathrm{GF}(8)$ field arithmetic |
| `src/rs_code.py` | Reed–Solomon code construction and verification |
| `src/decoder.py` | Syndrome lookup decoder and two-stage Tornado decoder |
| `src/tornado_circuit.py` | Classical bit-level expansion and noise model |
| `src/rs_circuit.py` | Stim circuit construction |

All modules import as `src.<module>`, so every script must be run from the repository root.

---

## Setup

### Requirements

- Python 3.10 or newer
- Git
- GitHub repository access

### Clone and create the environment

```bash
git clone YOUR_REPOSITORY_URL
cd YOUR_REPOSITORY_NAME
python -m venv .venv
```

Activate on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

Activate on macOS or Linux:

```bash
source .venv/bin/activate
```

Then install:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Dependencies:

```
numpy
matplotlib
stim
```

The reference paper used Stim 1.15 or 1.16. `scipy` is listed in some planning notes but is not currently imported by any module. [TBD: pin exact versions after a clean install on at least two machines.]

### Verify the environment

```bash
python -c "import numpy, matplotlib, stim; print('Environment OK')"
```

---

## Running the project

All commands run from the repository root.

```bash
# Full pipeline: build, verify, sweep, tables, scaling, Figure 3
python main.py

# Same, with a custom shot count
python main.py 1000000

# Stim circuit path at the three Table 1 error rates
python quantum_main.py

# Standalone Tornado-only sweep
python simulate.py
```

`main.py` writes `figure3.png` at 200 DPI to the working directory. Everything else prints to stdout.

A full run at 100,000 shots takes roughly 18–21 seconds per $p$ value across 17 values, so budget about six minutes. 

---

## Testing

There is currently no separate test framework — the 17 verification tests live inside `main.py` and run automatically before the simulation:

```bash
python main.py
```

Individual modules also have sanity checks under `if __name__ == "__main__":`:

```bash
python -m src.gf8       # GF(8) power table and arithmetic checks
python -m src.rs_code   # full construction with printed matrices
```


---

## Git and collaboration workflow

### Core rules

- `main` must remain runnable: `python main.py` should complete without failures.
- Do not commit feature work directly to `main`.
- Create each feature branch from an updated local `main`, and push it immediately.
- Require at least one teammate review per pull request, and independent review of any change to the mathematical code.
- Run `python main.py` before every push — the 17-test suite gates the simulation, so a passing run means the construction is intact.
- Do not commit `.venv`, `__pycache__`, `figure3.png` regenerations, or large raw output dumps.
- Do not change the column permutation, edge ordering, or $P$ derivation without team approval — downstream tests and recorded results depend on them.

### Create a branch

```bash
git switch main
git pull origin main
git switch -c <name>/<task>
git push -u origin <name>/<task>
```

### Normal work cycle

```bash
git status
git diff
python main.py
git add <files>
git commit -m "Describe the change"
git push
```

### Update a feature branch

```bash
git switch main
git pull origin main
git switch <your-branch>
git merge main
python main.py
git push
```

---

## Team

| Team member | Workstream | Primary files | Status |
|---|---|---|---|
| Adhiti Murthy | $\mathrm{GF}(8)$ field engine; Reed–Solomon construction | `src/gf8.py`, `src/rs_code.py` | Complete |
| Sarah Kate Hancock | Tornado architecture; Monte Carlo sampling | `src/tornado_circuit.py`, `simulate.py` | Complete |
| Philip Xiong | RS encoder circuit | `src/rs_circuit.py` | Complete |
| William Li | Syndrome lookup decoder; two-stage decoder: majority vote, RS lookup, failure accounting | `src/decoder.py` | Complete |

---


## Limitations and future work

The results reproduce the paper's expected behavior for all three codes, with clear limits.

Everything rests on strongly biased cat-qubit noise — the assumption that lets quantum errors be treated as classical bit flips. Real hardware also has phase flips, leakage, and measurement errors that this model ignores. With $d_Z = 1$ and a static single-shot decoder, the construction is not by itself fault-tolerant under realistic circuit noise; establishing a threshold would need multi-round decoding, noisy gates and measurements, and explicit treatment of the residual suppressed channel.

The results are simulation-only. Monte Carlo runs match the reference paper, but 100,000 shots limit visibility in the low-error regime, where millions of shots would be needed to resolve nonzero rates.

The $[[21, 9, 6]]$ and $[[63, 9, 18]]$ codes are toy-sized against what fault-tolerant hardware demands, which raises the open comparison: surface codes are general-purpose but qubit-expensive, while biased-noise codes trade generality for efficiency.

Possible extensions:

- circuit-level noise with noisy gates and measurements;
- repeated syndrome rounds and multi-round decoding;
- larger RS families and different inner codes;
- soft-decision decoding to beat the hard-decision lookup baseline;
- higher shot counts to resolve the low-$p$ regime and tighten the slope fit;
- direct comparison against surface-code overhead at matched logical error rates.

The broader claim the project supports: exploiting the structure of hardware noise, rather than treating all error types equally, lets classical coding theory suppress quantum errors efficiently. Fault tolerance is unlikely to come from one universal code, but from codes matched to their hardware.

---

## References

1. *Clifford-Only Quantum Reed–Solomon Codes and a Tornado Concatenation for Biased-Noise Cat Qubits*, arXiv:2607.13105v2. https://arxiv.org/pdf/2607.13105 · DOI: https://doi.org/10.48550/arXiv.2607.13105 — the reference paper reproduced here. Authors' code: https://github.com/Coderrexe/2026-Alice-and-Bob (not used in this reimplementation).
2. I. S. Reed and G. Solomon, *Polynomial Codes Over Certain Finite Fields*. https://sites.math.rutgers.edu/~zeilberg/akherim/ReedS1960.pdf
3. R. C. Bose and D. K. Ray-Chaudhuri, *On a class of error correcting binary group codes*. https://www.sciencedirect.com/science/article/pii/S0019995860902874
4. M. Grassl, W. Geiselmann, and T. Beth, *Quantum Reed–Solomon Codes*, arXiv:quant-ph/9910059. https://arxiv.org/pdf/quant-ph/9910059
5. D. Gottesman, *Surviving as a Quantum Computer in a Classical World* (QEC textbook draft). https://www.cs.umd.edu/~dgottesm/QECCbook-2024.pdf
6. Stim documentation. The reference is versioned as a wiki page per release, at `https://github.com/quantumlib/Stim/wiki/Stim-v<VERSION>-Gate-Reference` and `https://github.com/quantumlib/Stim/wiki/Stim-v<VERSION>-Python-API-Reference`. Cite the pages matching the installed version — check with `python -c "import stim; print(stim.__version__)"`. The API surface this project uses:

| Stim feature | Where used | Documentation page |
|---|---|---|
| `R` — reset to $\|0\rangle$ | `build_codeWord`, all 63 qubits | Gate Reference |
| `X` — Pauli bit flip | `build_codeWord`, message encoding | Gate Reference |
| `CX` — controlled NOT | `build_codeWord`, parity encoder from $P$ | Gate Reference |
| `X_ERROR(p)` — bit-flip noise channel | `apply_errors` | Gate Reference |
| `M` — $Z$-basis measurement | `simulator` in `quantum_main.py` | Gate Reference |
| `stim.Circuit` | `build_codeWord` | Python API Reference |
| `stim.Circuit.append` | throughout `src/rs_circuit.py` | Python API Reference |
| `stim.Circuit.compile_sampler` | `simulator` | Python API Reference |
| `stim.CompiledMeasurementSampler.sample` | `simulator` | Python API Reference |
 
---

## Acknowledgments

MIT Beaver Works Summer Institute, Quantum Software course.

Instructors: Saavan Shah · Mentors and reviewers: Melvin Lin

Thanks to the TAs for guidance on the stabilizer formalism and on Stim.

---

## License

[TBD: choose and add a license.]