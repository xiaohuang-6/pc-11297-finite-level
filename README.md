# A finite Lasserre level for four-dimensional packings

[Proof and dependencies](RESULT.md) for [PC-11297](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11297). The local geometric theorems in [Jaswal's December preprint](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/) imply exactness at level 58. The proof decomposes volume slack into nonnegative contributions of bounded degree in the packing-graph algebra. The question asks for some fixed level. No minimality is claimed.

Run `sh verify.sh` using Python 3 and no extra packages to check the auxiliary degree-13 polynomial by rational arithmetic and a small independent-set algebra example. Compare [check_output.txt](check_output.txt). These checks are additional to the written proof. They do not recheck the external author's geometric computer certificates or formally verify the full theorem.

Text and data under CC BY 4.0. Code under Apache-2.0.
