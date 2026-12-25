# A 20-state uniform-stationary counterexample to the spectral dissipation–coherence bound

**Cyrus White (whiteshade15)**, December 2026. *Preprint, not peer reviewed.*

**Abstract.** For a finite Markov jump process whose slowest relaxation mode is a complex pair −γ ± iω with ω ≥ γ, the conjectured spectral dissipation–coherence bound reads R = σγ/ω² ≥ 1, where σ is the stationary entropy-production rate. Newton [1] gave a counterexample with an exactly uniform stationary distribution on 32 states. We give one on 20 states, with rational rates and R ≤ 0.989698423538. A 21-state example has R ≤ 0.975025159485. Both are certified in exact arithmetic by two programs that use different methods. Combined with the lower bound proved in [1], the minimum size N_min of a uniform-stationary counterexample satisfies 5 ≤ N_min ≤ 20.

## Setting

Let Q be the generator of a connected continuous-time Markov chain on n states, with rates k(i→j) > 0 if and only if k(j→i) > 0. Stationarity is uniform exactly when, at every state, the total outgoing rate equals the total incoming rate. Then

σ = (1/n) Σ k(i→j) ln[ k(i→j) / k(j→i) ], summed over all ordered linked pairs.

The conjecture of Oberreiter, Seifert and Barato [2] is R ≥ 1 whenever the nonzero eigenvalues with largest real part are −γ ± iω and ω ≥ γ. It is already known to be false in general [3], and false at uniform stationarity [1]. The question addressed here is only how few states a uniform counterexample needs.

## Result

The network has n = 20 states (numbered 0 to 19) and 25 links. All rates are integers divided by 10 000:

| i | j | k(i→j)·10⁴ | k(j→i)·10⁴ | | i | j | k(i→j)·10⁴ | k(j→i)·10⁴ |
|--|--|--|--|--|--|--|--|--|
| 0 | 1 | 15785 | 6913 | | 8 | 17 | 3853 | 3392 |
| 0 | 10 | 9064 | 17674 | | 9 | 10 | 16874 | 8407 |
| 0 | 11 | 2664 | 2926 | | 9 | 17 | 1056 | 1138 |
| 1 | 2 | 13713 | 4841 | | 10 | 18 | 1769 | 1912 |
| 2 | 3 | 14619 | 5747 | | 11 | 12 | 19162 | 17071 |
| 3 | 14 | 19655 | 10783 | | 11 | 18 | 13883 | 16236 |
| 4 | 5 | 18786 | 9940 | | 12 | 13 | 13408 | 11317 |
| 4 | 13 | 3433 | 5524 | | 14 | 15 | 6845 | 4728 |
| 4 | 14 | 11039 | 17794 | | 15 | 16 | 17147 | 15030 |
| 5 | 6 | 14362 | 5516 | | 16 | 19 | 29938 | 27821 |
| 6 | 7 | 13804 | 4958 | | 17 | 18 | 15005 | 12509 |
| 7 | 8 | 16239 | 7393 | | 17 | 19 | 29696 | 31813 |
| 8 | 9 | 17605 | 9220 | |  | | |  |

**Certified statement.** Stationarity is exactly uniform; −γ ± iω is a simple pair, every other nonzero eigenvalue decays strictly faster, ω > γ, and R ≤ 0.989698423538 < 1. Approximate values are γ ≈ 0.424704, ω ≈ 0.425703, and next decay rate ≈ 0.425003.

The network has one strongly driven ring of 12 states (0–10 and 14), and eight further states that carry a much weaker net current and are attached to the ring at a few places. We describe this shape but do not claim to explain it.

## Verification

Both programs read the rates as fractions, check connectivity, two-way links and exact uniformity, and bound R from above.

- `certA.py` (needs mpmath): approximate eigenbasis, exact residual, isolated Gershgorin discs.
- `certB.py` (Python standard library only): exact characteristic polynomial, Routh count of the slow roots, root-distance bound.

Run `python3 certA.py rates20.json` and `python3 certB.py rates20.json`. Both also accept the 32-state network of [1] (`reference32_newton.json`), with R ≤ 0.993608503833.

## How it was found

The two-ring family of [1] uses equal rates along each ring, rings of equal length and regular coupling. We dropped these symmetries and minimised R by sequential quadratic programming with exact eigenvalue gradients, alternating with moves that merge, split or add states and links. The optimum was rounded to rationals so that uniformity holds exactly.

## Limits

- Minimality is not claimed. The best value found numerically was R ≈ 1.0045 on 19 states and R ≈ 1.020 on 18 states. These are failed searches, not proofs that no example exists.
- The violation is about 1 % and relies on finely tuned rates with two nearly equal decay rates. No physical or chemical realisation is proposed.
- Without the uniformity condition, a counterexample on 12 states is already known [4].
- A literature search on 24 December 2026 found no smaller uniform example. Unindexed work may have been missed.

## Use of AI

The search, both verification programs and this text were produced by Claude, an AI system by Anthropic, under the direction of Cyrus White (whiteshade15). The two programs use different algorithms but have the same AI author. No independent human expert has reviewed them.

## References

1. T. Newton, *Spectral Counterexamples to Dissipation–Coherence Bounds in Uniform-Stationary Markov Networks*, Zenodo 25101246 (2026).
2. L. Oberreiter, U. Seifert, A. C. Barato, *Universal minimal cost of coherent biochemical oscillations*, Phys. Rev. E 106, 014106 (2022), arXiv:2112.01607.
3. N. Shiraishi, *Second largest eigenvalue does not bound stationary entropy production*, arXiv:2609.34352 (2026).
4. S. K. Jason, *Current-Weighted Localization and Dynamic Spectral Spacing in a Certified Counterexample to the Dissipation–Coherence Conjecture*, Zenodo 21461547 (2026).
