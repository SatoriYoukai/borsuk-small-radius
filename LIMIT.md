# Reproducing the bounds in *Five-part partitions beyond the tetrahedral cone threshold*

The two source files check eight families of inequalities at squared radius
$r=0.31734$ and diameter one. The paper derives the constraints and explains
how the inequalities imply the partition theorem. Both programs use only
their standard libraries. All inputs, including the tables, are in the source.

## Running the checks

In a directory containing both files, run the following commands in a POSIX
shell or PowerShell 7. The test run used Python 3.10.11 and rustc 1.96.1.

```sh
python -B limit.py
rustc --edition=2021 -C opt-level=2 -C overflow-checks=yes limit.rs -o limit-check.exe && ./limit-check.exe
```

Use `python3` if needed. The executable name also works on Unix.
Keep overflow checks enabled. Both programs must exit successfully and
print `PASS`. Any unresolved box too small to split causes failure.

## Reading the output

AA compares two transfers of type A. AN compares type A with a transfer
from near a cone generator. For products, 1 and -1 are the endpoint signs.
Each count includes internal nodes. Rust and the first Python check count
only calls on box pairs that survive the individual box tests. The other
recursive Python checks count all calls. Each split gives two closed
intervals sharing the split point, so points between integer grid values
are covered as well.

The only line reporting a bound is `transfers AN`. It reports an upper
bound scaled by $10^{12}$, before adding $10^{-6}$ for the sign and
coordinate errors. Its value gives
$0.182545160280+0.000001<0.18266$.

### Python output

```text
transfers AA 9623
transfers AN 182545160280
mixed 98791
projection 1000 2405
projection 1070 4735
projection 1140 1211
projection 1200 1035
projection 1250 917
projection 1300 1015
projection 1350 1111
projection 1400 1523
projection 1440 1263
projection 1470 1431
projection 1500 1587
projection 1530 1841
projection 1560 1933
projection 1600 1897
projection 1650 2321
projection 1700 1959
projection 2000 175
PASS
```

### Rust output

```text
positive off 94448
positive controlled 585257
signs mixed off 454691
signs negative off 658
signs negative common 493951
products 1 1 6092082
products 1 -1 6482692
opposite 2338452
rows 1721742
PASS
```

## Finding the tests

Write $d=1/2-r$. Sort the horizontal magnitudes of the endpoints separately
as $a\ge b\ge c$ and $i\ge j\ge k$, with absolute heights $h,g$.
In the Rust output, *off* covers distinct choices of principal axes and
also a common axis with the same coordinate sign. A common axis in the
remaining tests has opposite coordinate signs.

| Test | Where to look | What is checked |
|---|---|---|
| `transfers` | `settled`, `near` | For different retained coordinates and a common target, the two numerical bounds on the negative inner product are strictly below $d$. The second uses a subdivision in $g$ and an affine bound in the truncated height. |
| `positive` | `feasible`, `good`, `l1` | Two positive endpoints cannot be off axis. On a common controlled axis both pass the original witness test at $1.05$ and at least one passes the additional test at $1.04$, together with the coordinate bounds. |
| `signs` | `feasible`, `mirror` | The mixed off-axis case and both cases for two negative endpoints are excluded. |
| `mixed` | `patch`, `tighten`, `edge`, `flat` | A mixed pair with a common controlled axis satisfies the positive and negative endpoint bounds, including the three norm inequalities. |
| `products` | `Cell`, `settled`, `fail` | Both the lower bound for a unit pair on one side and the upper bound across sides hold for each sign combination shown. Each ordered comparison starts with a positive endpoint. |
| `opposite` | `settled` in `opposite` | For one mixed pair on the third axis, the two linear implications are tested separately. Both apply at $a=i$. |
| `rows` | `TABLE`, `settled` in `rows` | The positive endpoint satisfies the height inequality. It also satisfies one of the three direct alternatives or all the conditions in one table row. |
| `projection` | `ROWS`, `psi`, `check` | The negative endpoint satisfies the single-point bounds for each row, including the conditional witness projection. The cases $\tau=1$ and $\tau=2$ have separate tests. |

## Arithmetic and subdivisions

* Rust uses signed 64-bit integers. The product of the two slack bounds
  in `products` uses 128 bits before division and a checked conversion back.
  Lengths have scale $S=10^6$. The constants `R`, `D`, `B`, `L` store
  $r,d,0.534884,0.212202$ at scale $S^2$. The square root functions
  `rt` and `rup` take the integer square root of the nonnegative part
  and that value plus one, respectively.
* The shared Rust search starts with two copies of
  $[0,.563330]\times[0,.325740]^2$ and heights in $[.045,.5]$.
  `Reg` stores the sign with the box, so swapping the boxes preserves it.
  The `products` search starts from $[0,.570]\times[0,.336]^2$ and
  recomputes the lower height and upper slack in each cell.
  Both searches split the widest weighted horizontal interval with
  weights $(3,2,2)$.
* Python uses arbitrary precision integers. The length scale is $10^6$
  in `transfers` and $10^9$ in `mixed` and `projection`.
  The operators `//` and `isqrt` round down. In `mixed`,
  `up` rounds a quotient up and `root` adds one to the integer square
  root. For a negative directional coefficient, negating a lower bound
  on its magnitude gives an upper bound.
* `transfers` starts each horizontal box at
  $[0,.564]\times[0,.326]^2$ and uses the same weights as Rust.
  `near` covers $[0,.153]$ by intervals of length $.0001$.
  `mixed` starts with four ratios in $[0,1]$ and splits a longest ratio
  interval. `projection` starts with $(i,j+k,g)$ in
  $[0,.564]\times[0,.720]\times[.045,.5]$ and uses weights $(10,10,9)$.
* The 15 rows in both files are in the same order. All six columns have
  scale $1000$. Rust selects rows using the first five columns.
  Python tests each row with its own sixth entry $\lambda$ and labels
  the output by the first entry $1000\tau$.
