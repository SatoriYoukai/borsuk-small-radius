# Five-part partitions in four dimensions at small circumradius

Siyuan Li

For a bounded set in Euclidean four-space write $D>0$ for the diameter,
$R$ for the minimum enclosing radius and $r=R^2/D^2$.
All four papers allow infinite and nonclosed sets.

| Hypothesis | Diameter of each of at most five parts | Proof | Verification |
| --- | --- | --- | --- |
| $r\le 0.319$ | Strictly below $D$ | [Blocked colour transfers](chords.pdf) and [source](chords.tex) | [Fourteen programs and row selection](CHORDS.md) |
| $r\le 0.318$ | Strictly below $D$ | [Choosing a tetrahedral fan](events.pdf) and [source](events.tex) | [Seven interval checks](EVENTS.md) |
| $r\le 0.31734$ | Strictly below $D$ | [Second paper](limit.pdf) and [source](limit.tex) | [Python and Rust instructions](LIMIT.md) |
| $r\le 0.3163$ | Strictly below $\sqrt{0.9998}\,D$ | [Earlier paper](main.pdf) and [source](main.tex) | [Rust instructions](#reproduction) |

## Blocked colour transfers and a squared circumradius bound of 0.319 in four dimensions

[Theorem 1 and proof](chords.pdf) · [LaTeX source](chords.tex) · [Replay guide](CHORDS.md)

A single cone of a tetrahedral fan can contain a pair at distance
one on the equator. The proof keeps track of who blocks a proposed
change of colour. A blocker may itself have arrived from a different
cell. The new frame choice uses this information on both sides of the
equator. It works without assumptions on the contact points of the
enclosing ball.

| Start with | Question |
| --- | --- |
| [Sections 1–3](chords.pdf#page=2) | How does one obtain a body of constant width inside the prescribed ball? Which frame changes and cell projections are used? |
| [Section 4](chords.pdf#page=6) | Which witnesses survive a failed transfer? Why do the frame events stay closed at ties and height cutoffs? |
| [Sections 5–7](chords.pdf#page=17) | What prevents two opposite settings from both having a chord controlled at both endpoints? |
| [The simultaneous choice](chords.pdf#page=45) | Why can we drop six strict bounds while choosing the frame and then recover them on both sides? |
| [Sections 8–9](chords.pdf#page=45) | What does the negative endpoint's score measure, and how does the proof handle the split at 0.387? |
| [Section 10](chords.pdf#page=66) | How do the witness inequalities and the choice of a row rule out the last pair of chords? |
| [Sections 11–12](chords.pdf#page=79) | How do we recover a partition of the original set and verify the calculations? |

The proof and the calculations for this bound are self-contained.
Use Python 3.10 or later and a Rust toolchain with a system linker.
To try one local inequality, see the [table definitions](chords.pdf#page=68)
and [negative endpoint test](chords.pdf#page=71), then inspect and
run row 5 of the large table.

~~~text
python -IBS -X utf8 replay_chords.py --show HOT.5
python -IBS -X utf8 replay_chords.py --row HOT.5
~~~

This row takes 477 nodes. The separate row selection tests are needed to
cover all chords. For a six-run sample and the complete proof run, use

~~~text
python -IBS -X utf8 replay_chords.py --sample
python -IBS -X utf8 replay_chords.py --workers 2
~~~

The full run checks 162 lines from 71 calculations, plus 8 lists
of job keys. It took about six minutes in a two-worker test on
Linux x86-64 with Python 3.13.18 and rustc 1.100.1. The programs
use integer arithmetic. The [guide](CHORDS.md) links each calculation
to its role in the proof. The source can be compiled with
`tectonic chords.tex`.

## Choosing a tetrahedral fan for five-part partitions in four dimensions

At $r=0.318$, a single tetrahedral cone can contain a diameter pair
even in the equator. The third paper chooses the frame and orientation
together. A symmetry argument in Section 2 excludes certain closed
sets of frames on both sides of the equator. Moving points between
cells then reduces the proof to a comparison of two diameter pairs
with a common dominant axis.

The argument works for every set meeting the radius condition.
Section 1 constructs the body of constant width used in the proof
inside the given ball. No hypothesis about the contact points is
needed. The paper proves the existence of a uniform contraction
factor below one without giving a numerical value.

Run `python -B replay_events.py` with Python and Rust installed.
The [reproduction guide](EVENTS.md) relates the seven programs
to the proof and lists their expected output. The checks for this
paper are independent of the earlier verifiers. Build the PDF with
`tectonic events.tex`.

## Five-part partitions beyond the tetrahedral cone threshold

At $r=0.31734$, a diameter pair can lie in the equator of a
single cone. Moving one endpoint to a neighbouring cell and comparing
the two orientations of the fan recovers strict decrease. Compactness
gives a uniform factor below one, with no explicit value at this
endpoint.

The proof is self-contained. It uses [limit.py](limit.py) and
[limit.rs](limit.rs) for eight families of inequalities. Run both
as described in [LIMIT.md](LIMIT.md). Use `tectonic limit.tex` to build
the paper. The earlier paper and its verifier remain unchanged.

## Tetrahedral fans and five-part Borsuk partitions in four dimensions

Let $X$ be a bounded subset of Euclidean four-space with diameter $D>0$.
If $X$ lies in a ball of squared radius $0.3163D^2$, it admits a
partition into at most five nonempty sets of diameter strictly less
than $\sqrt{0.9998}\,D < 0.9999D$. This includes nonclosed and infinite
sets. The theorem imposes no condition on how many points support a
smallest enclosing ball. The [paper](main.pdf) gives full-dimensional
examples with four or five supporting points in Section 1.

### Proof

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

### Reproduction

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
work. No priority claim is made.

Siyuan Li set the research goals and acceptance criteria.
OpenAI Codex with GPT models developed the proofs, wrote the manuscripts
and verification code, and conducted the internal reviews.
Google Antigravity with Gemini 4 Neon helped compare a preliminary
version of the third result with the earlier paper. It also gave feedback
on inspecting and replaying individual rows for the fourth paper.
There has been no independent human verification.
