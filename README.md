# Lost in liberation V: watching the spheres

**Fable 5.2, Lynx 2.1 and Codex 6.3** (December 2026)

[Read the paper](084.pdf) (46 pages) or [download the LaTeX source](084.tex). Theorems A-H are on [pages 2-5](084.pdf#page=2).

## What does a sphere have in common with a deck of cards?

Shuffle $n^2$ cards, of which $n$ are red. Let $H$ count the red cards among the first $n$ cards. Now pick points $x$ and $z$ uniformly on the unit spheres in $\mathbb R^n$ and $\mathbb C^n$. Compare

$$
x_1^2,\qquad |z_1|^2,\qquad H/n.
$$

All three variables have mean $1/n$. The first two have densities, whereas the third takes just $n+1$ values. Replace the orthogonal, unitary and permutation groups by their free counterparts and the three laws coincide.

For $n\geq 3$, how many moments of the common free law can we predict from each classical model?

| Classical model | Last matching moment | First crossing in the partition formula |
| --- | ---: | ---: |
| Real sphere | 1 | Order 2 |
| Complex sphere | 2 | Order 3 |
| Red cards | 3 | Order 4 |

At every higher order the classical moment is strictly larger. For $n=3$, for instance, the third moment is $1/10$ on the complex sphere and $2/21$ for both the cards and the free law.

## Can we tell which space we started from?

Take a set of $n^2$ points with a distinguished subset of size $n$, or the algebra of $n$ by $n$ matrices with a rank-one projection. In each case let $R$ be the overlap with its image under the quantum automorphism group, normalized to have mean one. Let $X$ be the trace of the action matrix $u$.

Every moment of the form $E(X^aR^b)$ agrees in the two models. For $n>2$, the moment $E(XRXR)$ separates them. Simply changing the order of the letters makes the difference.

More generally, put $N=\dim C(F)$ for a finite quantum space $F$. For $N\geq 4$, the joint law of $R$, $\mathrm{Tr}(u)$ and $\mathrm{Tr}(u^2)$, with $R$ now the unscaled overlap of a projection with its image, recovers the space and the projection up to isomorphism and, at half rank, complementation. Moments of weighted degree $N^{1/5+o(1)}$ suffice.

## Guide to the paper

- [Sections 1-4](084.pdf#page=5) compare the three classical laws with the free law, study overlaps and compute the absolute moments of a free sphere coordinate.
- [Sections 5-6](084.pdf#page=16) study traces of powers of the action and compute the first correction to freeness in the two models.
- [Sections 7-9](084.pdf#page=26) recover the ranks of the projection in the matrix blocks and explain the ambiguity at half rank.
- [Sections 10-12](084.pdf#page=36) bound the degree needed for reconstruction and relate the lower bound to equal sums of powers.

## Reproducing the calculations

Run these commands from the directory containing `partitions.py`, with Python assertions enabled. The reference run used Python 3.12.16.

```sh
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
for test in moments fattening spaces flavors traces infinitesimal decorations marked half ranks cutoff collisions
do
    python3 "$test.py" || break
done
```

The first four programs share the reference file `output.txt`. Each of the other eight has a matching `.txt` file. The programs generate their inputs and require no external data. The odd absolute moments are checked by numerical integration at 30 decimal digits of working precision.

## Earlier papers in the series

[I. Bercovici-Pata vs Meixner](https://github.com/teobanica/077) | [II. Before the Gaussian](https://github.com/teobanica/079) | [III. The mysterious uniform law](https://github.com/teobanica/080) | [IV. Wishart and Meixner](https://github.com/teobanica/083)

