# A Fano fivefold with a persistent node

Bernd Johannes Wuebben · 20 December 2026 · Revised 1 January 2027 · Preprint, version 3

[PDF](main.pdf) · [Paper page](https://bwuebben.github.io/papers/persistent-fano-node/) · [Zenodo](https://doi.org/10.5281/zenodo.25859701) · [LaTeX](main.tex) · [Source archive](submission-source.tar.gz)

We construct nonsmoothable nodal Fano varieties over ℂ in dimension five and in every dimension at least seven. In each of these dimensions we obtain an example with a single ordinary double point at which every small abstract deformation is locally trivial.

The fivefold is a divisor of bidegree $(1,1)$ on the product of a degree-one del Pezzo threefold and projective three-space. Varying the weighted sextic defining the threefold and the bilinear form defining the divisor gives all small deformations. The base point of the fundamental linear system forces the node to persist.

The examples in dimensions at least seven arise from a sharp smoothing criterion for well formed nodal weighted complete intersections. Let $n\ge3$ be the dimension and $I$ the sum of the weights minus the sum of the degrees. For $n+1-I\leq7$, smoothability fails precisely when cancellation of equal degrees and weights leaves degrees $2,12$ and weights $3,4$ together with $n+1$ copies of $1$. Exactly one node then persists.

In particular, every well formed nodal Fano complete intersection in a single weighted projective space admits a smoothing in dimensions four through six. The unrestricted question remains open in dimensions four and six.

## Building the paper

Run `latexmk -pdf -halt-on-error main.tex` in this directory with TeX Live. The source includes the bibliography. The proof of the classification uses the finite table on page 7 and requires no external computation.

© Bernd Johannes Wuebben. All rights reserved.
