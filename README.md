# Infinite families of uniform nut fullerenes

Tyvonne Boykin, Von Base Enterprises. 2 January 2027. Replaces the paper posted here on 31 December 2026.

**Paper:** [uniform-nut-fullerenes.pdf](uniform-nut-fullerenes.pdf), LaTeX source: [uniform-nut-fullerenes.tex](uniform-nut-fullerenes.tex)

## Correction, 2 January 2027

The first paper posted here, "Infinite families of nut fullerenes with bipartite edge frustration 6, 8 and 10", had two errors:

1. **It said the conjecture of Bašić and Fowler remains open for k >= 12.** Qwert-ly had already posted a [Lean proof for every even k >= 6](https://github.com/lefttosolve2/open-math-agents/pull/351716) on 24 December 2026. We had missed it. The cases k = 6, 8 and 10 were therefore not new either.
2. **Its proof had a gap.** Section 2 matched the cuts of the tube atom by atom, which fails at the first cut. The three families are correct. They are part of series B, C and D of the new paper, which proves them another way.

The old paper and its programs are kept in [superseded-2026-12-31](superseded-2026-12-31).

## The result

A nut graph is a graph whose adjacency matrix has a one-dimensional kernel spanned by a vector with no zero entry. In 2007 Sciriha and Fowler described two series of tubular fullerenes and found by computer that all members with at most 1000 atoms are nut graphs. They had no proof for all lengths. The paper proves it for every member of both series, and for two further series:

| Series | Atoms, for every r >= 0 | Bipartite edge frustration |
|---|---|---|
| First series of Sciriha and Fowler | 48 + 12r | 6 |
| Second series of Sciriha and Fowler | 60 + 48r (two shapes), 84 + 48r | 6 |
| C | 60 + 48r | 8 |
| D | 132 + 60r | 10 |

The paper does not claim the conjecture of Bašić and Fowler ([arXiv:2610.15679](https://arxiv.org/abs/2610.15679), Conjecture 46).

## Check it yourself

Python 3, standard library only, a few seconds:

```
cd anc
python3 verify.py
```

See [anc/README.md](anc/README.md).

## Status

The proof is computer-assisted. Claude, an AI model made by Anthropic, found the proof, wrote the programs and drafted the text, under the direction of the author, who is responsible for the content. Separate AI sessions checked the proof with their own programs. No human expert has checked it yet. Corrections are welcome: please open an issue.

Related work by the same author: [mostar-cut-edges](https://github.com/Tyvonneboykin/mostar-cut-edges).
