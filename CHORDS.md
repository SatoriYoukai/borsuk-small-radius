# Replaying the chord estimates for the bound 0.319

The [driver](replay_chords.py) runs the integer checks in the proof of the five-part bound in four dimensions. For diameter one, the containing ball must have **squared radius** at most 0.319. For diameter $D$, the hypothesis is a ball of squared radius at most $0.319D^2$. The paper supplies the geometric reductions, the choice of inequalities and the arguments that the cases exhaust the possibilities.

## Start here

Run these commands in the directory containing this file. Use Python 3.10 or later, with assertions enabled, and a working Rust toolchain with a system linker. Python 3.10.11 and rustc 1.96.1 are suitable. The programs use only the two standard libraries. All input parameters are in the sources.

~~~text
python -IBS -X utf8 replay_chords.py --sample
python -IBS -X utf8 replay_chords.py
~~~

The first command performs six small checks. The second runs **all 71 calculations** serially. For up to two concurrent jobs, use the following command instead of the second one.

~~~text
python -IBS -X utf8 replay_chords.py --workers 2
~~~

The driver builds fresh binaries in a temporary directory. It finds the files relative to its own location. Paths containing spaces or non-ASCII characters are supported. For each of the 71 calculations it checks the exit status and compares the output, line by line, with [chords.json](chords.json). A full run also compares eight lists emitted by the high-score program against the 46 ordinary job keys. These inventory checks are counted separately. A successful full run ends with

~~~text
Full replay passed. Matched 162 lines from 71 runs of 14 programs.
~~~

The driver prints its own headings in addition to the 162 lines. Unexpected output, a failed assertion, integer overflow in checked Rust arithmetic, or an unresolved box at termination causes failure. Node counts help detect changes in execution. The mathematical checks are the inequalities and the subdivision rules in the source files.

## Locate a calculation

Use `--list` for exact group names and row keys. Use `--show` to read a row's parameters and native invocation without compiling or running anything. Replace `--show` by `--row` to run it. Choose one mode per command. Only the full command above checks every case.

~~~text
python -IBS -X utf8 replay_chords.py --list
python -IBS -X utf8 replay_chords.py --group types
python -IBS -X utf8 replay_chords.py --group low.b
python -IBS -X utf8 replay_chords.py --show low.8.U
python -IBS -X utf8 replay_chords.py --row low.9.U
python -IBS -X utf8 replay_chords.py --group high.MX.1
python -IBS -X utf8 replay_chords.py --show high.U.2.Freen375000
python -IBS -X utf8 replay_chords.py --row high.MX.1.Swappedn0
python -IBS -X utf8 replay_chords.py --group aligned.rates0
python -IBS -X utf8 replay_chords.py --row HOT.5
~~~

A group name in the first column below runs the entire corresponding program. The first eleven programs take no native arguments. Single-row selection is available for the final three programs.

| Group and source | Runs | Lines | Where to use the result |
|---|---:|---:|---|
| [transfer](chords/transfer.py) | 1 | 6 | Two points transferred into the same target cell. The needed output is `AA 92503`. |
| [gates](chords/gates.py) | 1 | 16 | Near-corner regions, six near-axis bounds, seven fifth-colour comparisons and the alternative witness. |
| [types](chords/types.rs) | 1 | 12 | Single-chord classification. The mixed cases use M0–M2 and C0–C1, the double-positive cases P0–P2 and S0–S2. |
| [positive](chords/positive.rs) | 1 | 3 | Two controlled double-positive chords on opposite sides with opposite orientations. The separate example precedes the main count. |
| [ordinary](chords/ordinary.rs) | 1 | 2 | Location and signs of an ordinary controlled mixed chord. In the comment above `good`, (3) refers to the three comparisons combined in `mixed:permutation` in Section 6.1 of [chords.tex](chords.tex). |
| [witness](chords/witness.rs) | 1 | 3 | Lower bounds on projections of the negative endpoint's original witness. |
| [parallel](chords/parallel.rs) | 1 | 4 | A controlled mixed chord and a double-positive chord with the same designated axis. |
| [negative](chords/negative.rs) | 1 | 4 | Different designated axes and the choice of signs $(-,-,-)$ for $V$. |
| [critical](chords/critical.rs) | 1 | 11 | Different axes, signs $(-,+,+)$ for $V$, critical positive endpoint of the mixed chord. |
| [transverse](chords/transverse.rs) | 1 | 10 | The same choice of signs in the ordinary mixed case. |
| [pairing](chords/pairing.rs) | 1 | 9 | The three common product bounds and six further tests for two double-positive chords on the third axis. |
| [low](chords/low.rs) | 3 | 22 | A mixed chord and a double-positive chord on the third axis, score of the negative endpoint at most .387. |
| [high](chords/high.rs) | 50 | 50 | The complementary high-score argument, with the boundary .387 allowed again. |
| [aligned](chords/aligned.rs) | 7 | 10 | Two mixed chords with the same sign of the dominant coordinate at their negative endpoints. |

In `transfer`, the relaxed parameters $r=.320$ and minimum height .028 apply to the two-transfer estimate because the hypotheses at .319 and height at least .045 imply the weaker single-point bounds. The driver retains the ancillary outputs of this program. For the near-corner, fifth-colour and alternative-witness tests at .319 use `gates`. Its six `axis` lines follow the multipliers 1.241, 1.235, 1.215, 1.182, 1.125 and 1.030, in order.

In `witness`, the two rows with `free=false` concern a controlled dominant axis of the negative endpoint. The `near=true free=true` row is a further conditional estimate for the third axis. In `parallel` and `negative`, cases 0, 1 and 2 denote the double-positive chord, the ordinary mixed chord and the critical mixed chord, respectively. In `critical` and `transverse`, the eight three-digit codes following `P` distinguish the two axis assignments and both secondary-coordinate orders at each of the two positive endpoints.

## Inspect a product comparison

For `low` and `high`, write the mixed chord as $(X,Y)$ and the double-positive chord as $(U,V)$. The negative endpoint is $Y$. The first point in a comparison is $X$ or $U$. The second is $V$ for PP and $Y$ for PN. The score used to split these arguments is

$$
s_Y=\frac{a_Y}{1+(.319-\lVert Y\rVert^2)/(2\cdot .181)},
$$

where $a_Y$ is the magnitude of the dominant coordinate. A single product comparison only applies under its stated conditions. The proof combines one comparison on each side of the horizontal hyperplane with two across that hyperplane.

### Low score

The groups `low.a`, `low.b` and `low.c` use rows 1–3, 4–9 and 10–11, respectively. Each row runs twice. For instance, `low.8.U` selects row 8 with $U$ first. Its expected line is

~~~text
8 1 622651 0 PASS
~~~

The fields are row number, first-point code (−1 for $X$, 1 for $U$), PP nodes, PN nodes and status. A zero count denotes a comparison supplied elsewhere. Rows 1, 3 and 9 use the common PP bounds, and row 11 reuses the PP result of row 10. Row 8 uses the reduced PP bound $T=(b-c)k$ together with the PN comparison of row 2. Row 9 uses $T=0$ on PN. In the row descriptions $J_Z(q)$ means that the horizontal witness coefficients at $Z$ satisfy $A\le q(B+C)$.

### High score

The four columns X, U, MX and MU encode choices made in the secondary-witness comparison. For an ordinary job, group 1 restricts the original witness at $Y$ and group 2 restricts the one at $V$. A cap affects only comparisons involving that endpoint. The column and role determine the first point.

| Column | First point X | First point U |
|---|---|---|
| X | Ordered or Gap | Free |
| U | Free | Ordered or Gap |
| MX | Mean | Swapped |
| MU | Swapped | Mean |

The `p` or `n` following a role specifies PP or PN. The trailing integer is the lower endpoint of the interval for the first point's dominant magnitude $a$, multiplied by $10^6$. The default interval is $[0,.570]$. In column U, group 2, `Freen` uses cuts at .375, .379 and .386, and `Orderedp` uses .430, .450 and .496. Consecutive intervals share their endpoints. Thus `high.U.2.Freen375000` checks $X,Y$ with $.375\le a_X\le .379$. This PN test uses the group 2 weights without imposing a cap on $Y$. It is a large calculation. Inspect it with `--show` first.

The 46 ordinary jobs are supplemented by four sign jobs, one per column, such as `high.U.3.sign`. Each combines the reduced PP comparisons. Columns X and U also include the zero-bound PN comparisons in that invocation.

## Inspect an aligned-chord row

This argument orders negative endpoints by a different quantity, $\mathcal M(Y)=i-.9\delta_Y$, where $i$ is the dominant magnitude and $\delta_Y=.319-\lVert Y\rVert^2$. The driver uses M for this quantity. The argument first proves local estimates for negative endpoints, then checks that suitable estimates can be chosen for every remaining pair. The local tests and the selection tests have distinct roles.

| Row keys, numbered from 1 | Parameters in thousandths | Local test |
|---|---|---|
| `TABLE.1` through `TABLE.27` | $\tau,L,W,E,\kappa,\lambda,\beta$ | `check` for tail or two-witness estimates |
| `POLE.1` and `POLE.2` | $\tau,L,W,E,\kappa,s,C_1,C_3,C_2$ | `triple` for near-axis projections |
| `HOT.1` through `HOT.1062` | same as POLE | `triple` for ordinary and upper projections |

Use the order in the source arrays for row numbers. In the paper, the four tails are displayed separately. They are `TABLE.9`, `TABLE.25`, `TABLE.26` and `TABLE.27`, with $W=0$ and only $\tau,L$ in use. Reading the other 23 rows down the left block then down the right gives rows 1–8 and 10–24. In POLE the value $C_3=0$ is a marker. In HOT the stored value `C1=1300` marks the 62 upper rows. The other 1,000 are ordinary rows.

For example, try

~~~text
python -IBS -X utf8 replay_chords.py --show HOT.5
python -IBS -X utf8 replay_chords.py --row HOT.5
~~~

The fifth HOT row has Rust index 4. It gives $(1445,385,390,116,2050,100,627,875,505)$ before division by 1000. It belongs to the interval $[.385,.390)$, using the closed interval for the estimate. The native test returns 477 nodes. The row test calls the same `verify_tables` and `base_row` or `projection_row` functions as the table stages. With $w=j+k$ for the two smaller magnitudes $j,k$ and $g$ the absolute height, the initial box for $(i,w,g)$ is $[0,.565]\times[0,.720]\times[.045,.5]$.

The full table stages are `aligned.base` for TABLE and `aligned.rates0`, `aligned.rates1` for the even and odd **zero-based** indices of POLE followed by HOT. Each parity covers 532 rows. The reference outputs give the stage totals. The four table rows in `--sample` have additional individual counts stored in the driver. For other single table rows the driver checks the returned parameters and a positive count after the native assertions pass.

The four selection stages are `aligned.axis`, `aligned.low`, `aligned.mid` and `aligned.high`. The latter three cover $i$ on $[0,.420]$, $[.420,.450]$ and $[.450,.565]$. In particular, the last HOT interval $[.500,.505)$ has **no rows**. The function `visit` tries BASE first, including $(1810,500,1700)$. An empty HOT interval cannot by itself settle a box. Unresolved cases need another bound or further subdivision. A local test alone establishes neither the availability of its row nor coverage of all intervals.

## Run a native checker directly

The Python checks use integer arithmetic and require assertions. For example, run `python -IBS -X utf8 chords/gates.py`. For Rust, use edition 2021 and keep overflow checks enabled. The following examples assume an existing writable directory named `scratch`. On Windows, append `.exe` to the executable names.

~~~text
rustc --edition=2021 -C overflow-checks=yes -C codegen-units=1 -C opt-level=2 chords/low.rs -o scratch/low
scratch/low row 8 U
rustc --edition=2021 -C overflow-checks=yes -C codegen-units=1 -C opt-level=2 chords/high.rs -o scratch/high
scratch/high MX 1 list
scratch/high MX 1 Swappedn0
rustc --edition=2021 -C overflow-checks=yes -O chords/aligned.rs -o scratch/aligned
scratch/aligned row HOT 5
~~~

The driver uses the same flags for `pairing` as for `low`. The eight remaining Rust programs use `-O -C codegen-units=1` with edition 2021 and overflow checks. For native batch runs, pass `a`, `b` or `c` to `low`. For `high`, pass a column and then either `1 KEY`, `2 KEY` or `3 sign`. Use `list` in place of KEY to enumerate the ordinary jobs for that column and group. For `aligned`, pass one stage name without the `aligned.` prefix.

The checkers enclose real variables in boxes. Integer endpoints encode bounds, usually with lengths scaled by $10^6$ and squared lengths by $10^{12}$. Multiplier and table scales are local to each estimate. When checking a subdivision, follow the orientation of each bound through integer division, square roots and comparisons. Check also that the children cover the shared boundary. A successful full replay confirms that the stated finite tests pass. Applicability of each test to the configurations in the proof still requires the corresponding argument in the paper.
