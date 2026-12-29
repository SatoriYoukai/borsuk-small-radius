# Verifying *Choosing a tetrahedral fan for five-part partitions in four dimensions*

The [paper](events.pdf) treats diameter one and squared radius $0.318$.
Sections 1–3 give the completion, frame selection and common inequalities.
Sections 4–8 reduce the remaining geometric claims to finite interval tests.
Section 9 concludes the proof. All inputs are in the sources.

## Running the seven programs

From the repository root run

~~~sh
python -B replay_events.py
~~~

Use `python3` if needed. The test run used Python 3.10.11 and rustc 1.96.1
with a working linker. The programs use only the standard libraries.
The [driver](replay_events.py) runs each Python file with `-IBS` and
checks that assertions are enabled. It compiles the Rust programs in a
temporary directory with the options below. The checks run sequentially.
The driver exits on failure of any process. A successful run ends with
`All seven programs passed.` and exit status zero.

For a separate check of Section 7, for instance, run all four batches
below with a compiler supporting integer square roots. The executable
name ending in `.exe` also works on Unix.

~~~sh
rustc --edition=2021 -C opt-level=2 -C codegen-units=1 -C overflow-checks=yes events/pairs.rs -o pairs.exe
./pairs.exe basic
./pairs.exe A
./pairs.exe B
./pairs.exe sign
~~~

## How the calculations enter the proof

Lengths have scale $10^6$. The programs enclose a continuum of
parameters in closed boxes. Both children contain the split point.
A rejection must be valid throughout its box. The code bounds square
roots with integer arithmetic and rounds outwards as detailed in the
paper. An unresolved box that cannot be split causes failure.

| Section | Source | Checks |
| --- | --- | --- |
| 4 | [base.py](events/base.py) | The line `N` checks the initial region near the diagonal directions. The additional `AA` and `fifth` checks are redundant. |
| 4 | [fifth.py](events/fifth.py) | The two height ranges for the witnesses and two sets of bounds for the fifth part. |
| 4 | [transfers.py](events/transfers.py) | Compatibility of two transfers, including the option of retaining a dominant controlled axis. |
| 5 | [axes.rs](events/axes.rs) | The two positive-endpoint tests and the five numbered cases for mixed or negative endpoints. |
| 6 | [mixed.rs](events/mixed.rs) | The support directions from a mixed pair with a controlled dominant axis. |
| 7 | [pairs.rs](events/pairs.rs) | Eight comparisons. The two signs on each line refer to the endpoints in order. |
| 8 | [last.rs](events/last.rs) | One mixed pair, seven tail estimates and the 32 rows of the witness table. |

The lines with node counts report search statistics. Their size alone
does not certify an inequality. The proof uses the tests that justify
discarding boxes and the successful exhaustion of the remaining cover.
In the output of the last program, `tail` and `row` give the first two
parameters in thousandths, then the count.

## Output of the driver

~~~text
base.py
AA 12034
N 1730
fifth 600 2231
PASS
fifth.py
near [5750, 2093, 3657]
low [6279, 3255, 3024]
fifth 1624 2319
fifth 1017 2249
PASS
transfers.py
15237
axes.rs
constant checks PASS
controlled=false nodes=248657 PASS
controlled=true nodes=308186 PASS
kind=0 nodes=867637 PASS
kind=1 nodes=295 PASS
kind=2 nodes=1251 PASS
kind=3 nodes=14364927 PASS
kind=4 nodes=589025 PASS
mixed.rs
constants PASS
nodes=10638117 PASS
pairs.rs
Basic 1 -1 1429619 PASS
Basic -1 -1 84397 PASS
A 1 1 11617877 PASS
A 1 -1 20174781 PASS
B 1 1 2760868 PASS
B 1 -1 25220221 PASS
PPsign 1 1 286164 PASS
PNsign 1 -1 1080 PASS
last.rs
mixed 581017
tail 1000 0 10287
tail 1160 455 189
tail 1300 460 229
tail 1400 465 423
tail 1440 470 377
tail 1700 495 275
tail 2000 530 183
row 1160 320 2857
row 1160 360 839
row 1300 360 1739
row 1300 397 889
row 1400 397 1601
row 1400 407 1705
row 1440 407 2775
row 1440 438 1009
row 1470 411 3111
row 1500 414 2635
row 1520 417 3271
row 1540 420 4463
row 1550 422 5127
row 1555 423 12555
row 1560 425 9225
row 1565 426 6515
row 1570 427 6571
row 1575 428 7113
row 1580 430 6767
row 1585 431 6027
row 1590 433 5239
row 1595 435 13487
row 1600 437 8769
row 1605 439 12359
row 1610 442 4909
row 1620 446 4569
row 1640 451 7945
row 1660 456 10473
row 1680 460 6063
row 1700 466 3611
row 1700 470 3049
row 1700 483 673
PASS
All seven programs passed.
~~~

