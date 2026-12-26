# PC-6775: Vanishing Minimum Density for Collectively Jammed Congruent Sphere Packings in Dimension Twelve

Complete solution to **PC-6775** (*Minimum density of collectively jammed equal-sphere packings*) in dimension $d=12$, proving $\phi_{\min}(12)=0$.

## Main Result

**Theorem (`PROOF-6775.md`)**: For the fixed-cell collective-jamming problem PC-6775 in dimension $d=12$, $\phi_{\min}(12)=0$. Specifically, for every integer $N\ge 4$, we construct a collectively jammed periodic packing of congruent unit-diameter hard spheres in $\mathbb{R}^{12}$ with $2(4N+3)$ spheres per base cell, packing fraction $O(N^{-1})$, and—via prime-order cyclic lattice covers backed by a full-rank character bar matrix—fixed periodic cells whose shortest nonzero period vector grows without bound while preserving collective jamming and packing fraction.

All spheres have identical diameter $1$ (including at the joins). No claim is made for dimensions $2\le d\le 11$ or for variable-cell (strict) jamming.

## Contents

- `paper.pdf`, `paper/main.pdf`, `paper/main.tex` — Compiled self-contained manuscript.
- `PROOF-6775.md` — Full mathematical proof.
- `scripts/exact_6775.py` — Exact symbolic/algebraic verification of strip polynomials, stress balance, mixed/near equations, and flat-distance table.
- `scripts/check_join_6775.py` — Independent verification of contact shift pairs, gap lower bound ($>0.006872$), and join equation ranks across 10 rational parameter sets.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Sanitized research trajectory and session trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 checksums.

## Reproduction

```bash
python3 scripts/exact_6775.py
python3 scripts/check_join_6775.py
shasum -a 256 -c SHA256SUMS
```
