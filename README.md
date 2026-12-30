# A unified candidate proof of four Mahler measure identities in Boyd's family

**Huimin Zheng · 31 December 2026 · Number theory (11G40)**

[Read the 20-page paper](paper.pdf) · [LaTeX source](paper.tex) · [Computations](replay/) · [How to cite](CITATION.cff)

For $P_k=k+x+x^{-1}+y+y^{-1}$, let $m(P_k)$ be its logarithmic Mahler measure. The associated elliptic curve has equation $E_k:V^2=X(X^2+(k^2-8)X+16)$. Theorem 1.1 gives

$$
m(P_k)=\frac{L'(E_k,0)}{d_k}
$$

**under Hypotheses 5.1, 6.1 and 6.2 for each curve**. The table gives the proposed ratios and the separate, unconditional numerical enclosures for $|L'(E_k,0)/(d_k m(P_k))-1|$.

| Parameter $k$ | Conductor | $d_k$ | Relative error below | Digits to spare in the integer test |
|---:|---:|---:|---:|---:|
| 23 | 1311 | 6 | $10^{-8600}$ | 74 |
| 27 | 2139 | 12 | $10^{-8600}$ | 73 |
| 35 | 42315 | 224 | $10^{-8560}$ | 31 |
| 41 | 22755 | 112 | $10^{-8560}$ | 32 |

## The argument and its scope

[Section 2](target.tex) constructs two modular units at twice the conductor. A single degeneracy map gives a symbol $T$ with regulator $H L'(E_k,0)$. This part of the construction works more generally for odd $k>4$ with positive root number and gives a nonzero target when $L(E_k,1)\ne 0$. The proof keeps the integer multiplier $H$ throughout. [Section 3](two.tex) treats the two-adic descent, including the two extra lifting obstructions, and [Section 4](three.tex) gives finite-field certificates at three.

[Sections 5 and 6](comparison.tex) specify what is needed from synthetic arithmetic cohomology (SAC). The three inputs require compatible marked comparisons, a common diagram of sections, and simultaneous interpolation on two tables for the same tower. **Verifying these applications of SAC remains open in this manuscript.** The single-table estimates alone do not establish the third input.

With those inputs the reduced denominator of $H L'(E_k,0)/m(P_k)$ is less than $2^{28300}$. [Section 7](real.tex) bounds a specific integer in absolute value by less than one. The real intervals alone give no such integrality.

## Reproduce the calculations

Run the commands from the repository root. The tests used Python 3.12, python-flint 0.9.0 (Arb) and, for the longer runs, PARI/GP 2.15.5. Leave Python assertions enabled. The first group needs no GP installation.

~~~sh
python -m pip install python-flint==0.9.0 cryptography
python -B replay/verify.py
python -B replay/review.py
~~~

The default run checks the central values and local factors, the two-adic enumeration, the residual cups, the size constants and the tails. It also compares a 160 by 160 grid against direct point counts and incomplete gamma functions to 110 decimal places.

With `gp` on the system path, select either the short check or the full calculation.

~~~sh
python -B replay/review.py --gp
python -B replay/review.py --full --workers 5
~~~

The short calculation uses 140 places. The full calculation rebuilds coefficient tables with up to 21,440,672 entries and needs several GB of available memory. The original outputs for [23 and 27](replay/extend_interval.out) and [35 and 41](replay/many_interval.out) include the enclosures. Timings depend on the machine. The checks do not verify the SAC inputs.

To build the manuscript run `pdflatex -no-shell-escape paper.tex` twice with a TeX distribution that includes Latin Modern, AMS, microtype, xurl and hyperref. The [manifest](MANIFEST.sha256) covers the paper, sources, scripts and transcripts. Its Ed25519 signature uses the public key in this snapshot. Pin the Git commit when citing the files. The signature checks consistency within the snapshot and does not authenticate the author's identity.

## References and review status

The numerical predictions are recorded in [Boyd's paper](https://doi.org/10.1080/10586458.1998.10504357) and [Rogers, Table 1](https://arxiv.org/html/2612.29574v1). The comparison follows the earlier candidates for [conductor 231](https://hexagonmath.org/2612.12488v1) and [conductor 195](https://hexagonmath.org/2612.12642v1), with [SAC sources fixed at 0364b3e06d1c](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/lean/docs/387.md). The four arguments do not assume the previous two Mahler measure identities.

OpenAI Codex and its subagents developed the arguments, wrote the manuscript and code and carried out internal checks. No part of the proof has been checked and understood by a human. There has been no external peer review or formal verification.

The manuscript is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
