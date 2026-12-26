# Tetrahedral fans and five-part Borsuk partitions in four dimensions

Siyuan Li

Let $X$ be a bounded subset of Euclidean four-space with diameter $D>0$.
If $X$ lies in a ball of squared radius $0.3163D^2$, it admits a
partition into at most five nonempty sets of diameter strictly less
than $\sqrt{0.9998}\,D < 0.9999D$. This includes nonclosed and infinite
sets. The theorem imposes no condition on how many points support a
smallest enclosing ball. The [paper](main.pdf) gives full-dimensional
examples with four or five supporting points in Section 1.

## Proof

A choice of frame bounds the supports of the set in five directions
and their negatives. We divide a projection into four tetrahedral
cones. Long pairs in any one cone cross the projection hyperplane.
We collect their endpoints from one side, allowing some to move to
neighbouring cones. A product of four weights rules out failure on
both sides. The remaining endpoints on a successful side form the
fifth part, after a small thickening.

The [source](main.tex) gives the geometric proof and the subdivision
rules. The [verifier](verify.rs) checks the three inequalities in
Lemma 5. It uses integer arithmetic to cover the continuous parameter
domain, including ties and boundary points. It needs no input files
or third-party crates.

## Reproduction

The following commands were tested with Rust 1.96.1 and Tectonic 0.17.0.
Keep integer overflow checks enabled. On Windows use `.\verify.exe`
in place of `./verify`.

~~~sh
rustc --edition=2021 -O -C overflow-checks=yes verify.rs
./verify
tectonic main.tex
~~~

A successful verification exits normally with this output.

~~~text
+1 +1  2475344 nodes
+1 -1  2042989 nodes
-1 -1  2110 nodes
PASS
~~~

## Scope and disclosure

The general four-dimensional Borsuk problem remains unresolved by this
argument. No priority claim is made.

Siyuan Li set the research goals and acceptance criteria.
OpenAI Codex with GPT models developed the proofs, wrote the manuscript
and verification code, and conducted the internal reviews.
There has been no independent human verification.
