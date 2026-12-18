# Lost in liberation V: watching the spheres

These finite checks accompany the proofs. Run the scripts from this directory
with Python 3, SymPy and mpmath. The reference run used Python 3.12.16,
SymPy 1.14.0 and mpmath 1.3.0. No external data or random seeds are needed.

    python3 -m pip install sympy==1.14.0 mpmath==1.3.0
    python3 moments.py
    python3 fattening.py
    python3 spaces.py
    python3 flavors.py
    python3 traces.py
    python3 infinitesimal.py
    python3 decorations.py
    python3 marked.py
    python3 half.py
    python3 ranks.py
    python3 cutoff.py
    python3 collisions.py

Assertions must be enabled. A failed check raises an exception. The first
four outputs appear in order in output.txt. Each of the remaining scripts
has its own reference output in the corresponding .txt file.
Equivalent symbolic expressions can print differently across versions.

- partitions.py provides the partition and Gram matrix routines. Its
  positions start at 0. Joins are in the full partition lattice.
- moments.py compares the classical, free and spherical moments through
  order 4. It checks the general kurtosis formulas and the factored fourth
  moment difference symbolically.
- fattening.py tests the bijection, loop count and connected pairings
  for k from 1 to 5.
- spaces.py sums over ordinary matrix units using inverse squared norms.
  It checks the Gram matrices and every diagonal rank pattern in six
  algebras through order 4.
- flavors.py compares the even moments with Weingarten integration through
  order 8 symbolically and at orders 10 and 12 for n = 2, 3, 5. Through
  order 24 it checks the original q-formula and the monic reduced
  denominators using cyclotomic polynomials. It also checks the signed
  fourth moment and compares odd absolute moments with quadrature.
- traces.py checks low-order trace moments and the unique highest genus
  contribution for g = 1, 2, 3. It tests connected partitions for words
  of total tensor length at most 8. It also checks both overlap covariances
  on four algebras using matrix units, including noncommuting projections.
- infinitesimal.py checks both of the puzzle models by inverting the
  normalized Gram matrix modulo 1/n^2 and taking free cumulants on all
  467 words up to six tensor positions. A second computation uses the
  full rational inverse through five positions. Here and in the next two tests,
  0 is an overlap, j > 0 is Tr(u^j) and -j represents the adjoint.
- decorations.py sums over ordinary matrix units for the full block
  with several complex projections in M_2, including adjoint trace
  words. It checks both formulas of Theorem 6.1 and the M_4 angle
  example of Section 7.
- marked.py verifies the symbolic XRXR difference and compares terms
  for X^a R^b through degree six. Direct sums over matrix units check
  half rank at N = 4, 8 and the two reconstruction coefficients at
  N = 8, 17. Here r in the output is R minus its mean.
- half.py counts the leading diagrams in Sections 8 and 9 by direct
  enumeration of noncrossing partition pairs, including the case of
  deleting an unmarked edge. It uses r = 4R-N. It counts contributions
  and checks vertex parity. Noncancellation uses the theorem of Brannan
  and Collins cited in the paper. It does not invert high-order matrices.
- ranks.py tests the final inversion from the even sums and products of
  odd sums for small ranks, the N = 84 example, and the binomial
  power-sum identities for k from 1 to 20.
- cutoff.py checks the degree inequalities of Theorem 10.1 for 553072
  pairs of noncrossing partitions. It treats all 287 words of weighted
  degrees one through six up to rotation and reversal. It includes
  isolated marks and repeated marks on a face. Two further individual
  diagrams attain the bounds for odd products in degrees 9 and 11.
- collisions.py finds equal power sums using binomial moments, tests
  scalar padding and partial complementation in Section 12, and checks
  the passage to one block size in Theorem 12.6. It verifies the rank
  invariants by exact arithmetic. The first distinguishing degrees
  reported by this script follow from Theorem 10.1.

The algebraic checks are exact. The odd absolute moments use 30 decimal
digits of working precision. For n = 3, 4, 7 the series and angle integral
for orders 1, 3, 5 must agree to absolute error below 1e-15. For n = 2
the series truncated after 20000 terms is compared with 2/(k+2) to 1e-6.
