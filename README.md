# Continuum estimates for the loaded JT receiver

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
software, verification and writing.

[Paper](proof.pdf) · [Source](proof.md) · [Checks](check_output.txt)
· [Work log](log.md) · [Research record](trace/actions.jsonl)

Partial result on [PC-90044](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90044)
for the [revised three-plus-three protocol](https://github.com/OpenRSI-Foundation/physics-commons/issues/730).

- Sections 1–3 give a full-space field norm bound below 9.21
  and a trace error below 4.1e-19 **for the specified energy
  and polynomial truncations only**. Section 4 certifies the
  cold packet mass separately.
- Sections 5–6 fold the boundary algebras into one trace,
  integrate out matter momenta, and give an effective finite
  integral reduction with no primary cutoff. The proof links
  the structural inputs from Xu and the Bessel identity.

The reduction is analytic. The programs check the quantitative
bounds and examples, not the entire integral computation.
The sign of the loaded Choi partial transpose is not decided.

## Reproduction

No official sign checker. Use Python 3.12, python-flint 0.9.0
(Arb), and for the independent numerical diagnostic NumPy 2.5.5
and SciPy 1.18.1.

```sh
python3 -ISB budget.py
python3 -B cold.py
python3 -B cold.py 210 185 320
python3 -ISB pairs.py
python3 -B direct.py
pandoc proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

The first program uses rational bounds, the next two commands
include analytic quadrature errors and interval evaluation.
The last two programs check a discrete contraction identity
and the normalization by an alternative integral, respectively.
The record contains timestamped research calls and outputs with
excerpts from mixed calls and long sources. Private data,
administration and unrelated work are omitted.
