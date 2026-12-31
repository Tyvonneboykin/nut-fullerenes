# Infinite families of nut fullerenes with bipartite edge frustration 6, 8 and 10

Tyvonne Boykin, Von Base Enterprises. First made public on 31 December 2026.

**Paper:** [nut-fullerenes.pdf](nut-fullerenes.pdf) (5 pages), LaTeX source: [nut-fullerenes.tex](nut-fullerenes.tex)

## The result

N. Bašić and P. W. Fowler ([arXiv:2610.15679](https://arxiv.org/abs/2610.15679), Conjecture 46) conjectured that for every even k >= 6 there are infinitely many nut fullerenes with bipartite edge frustration k.

The paper proves this for **k = 6, 8 and 10**. The conjecture remains open for k >= 12.

A nut graph is a graph whose adjacency matrix has a one-dimensional kernel spanned by a vector with no zero entry. The bipartite edge frustration is the least number of edges whose deletion makes the graph bipartite.

Each fullerene is a tube with the same cap at both ends. Its face spiral is the cap, then L hexagons, then the cap reversed. For every integer r >= 0:

| k | Cap | L | Atoms |
|---|---|---|---|
| 6 | 556656566655 | 68 + 480r | 180 + 960r |
| 8 | 55665666555 | 58 + 4800r | 156 + 9600r |
| 10 | 666555665666666655 | 62 + 94380r | 192 + 188760r |

## Why finitely many checks are enough

1. **A full kernel vector survives.** An integer kernel vector with no zero entry has values that repeat along the tube, so the repeating part can be inserted again and again.
2. **The nullity stays 1.** Modulo a small prime, one layer of the tube acts on the kernel as an invertible matrix. It has finite order, so the nullity modulo that prime repeats with the length of the tube, and the true nullity is never larger.
3. **The frustration stays k.** Each cap holds six pentagons. A pairing of the pentagons that crosses the tube already costs more than k in the shortest tube.

## Check it yourself

Python 3 and numpy, a few seconds each:

```
cd anc
python recheck.py
python dense.py
```

`recheck.py` checks every item in the proof with exact integer and modular arithmetic. It was written from the definitions, without reference to the first program (`prove_family.py`). See [anc/README.md](anc/README.md).

## Status

The proof is computer-assisted. Claude, an AI model made by Anthropic, found the families, developed the proof, wrote the programs and drafted the text, under the direction of the author, who is responsible for the content. The work has not yet been peer reviewed, and no outside expert has checked it yet. Corrections are welcome: please open an issue.

Related work by the same author: [mostar-cut-edges](https://github.com/Tyvonneboykin/mostar-cut-edges).
