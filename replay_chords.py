"""Replay the integer checks for the squared-radius bound 0.319."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Enable Python assertions. Remove -O or -OO.")

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "chords"
EXPECTED = "a0826fd881510a6497fc573e84d2fb304a1b854705c3e1c6342bc2d846e5c318"
SINGLE = {
    "transfer": "Compatibility of transfers into the same cell at the relaxed bound .320",
    "gates": "Near-corner regions, six near-axis bounds and fifth-colour compatibility",
    "types": "Classification of a single remaining chord",
    "positive": "Two controlled double-positive chords in opposite attitudes",
    "ordinary": "Structure of an ordinary controlled mixed chord",
    "witness": "Projection of the negative endpoint's original witness",
    "parallel": "Mixed and double-positive chords on the same controlled axis",
    "negative": "Different controlled axes, signs (-,-,-) for V",
    "critical": "Different controlled axes, signs (-,+,+) for V, critical mixed chord",
    "transverse": "Different controlled axes, signs (-,+,+) for V, ordinary mixed chord",
    "pairing": "Common product bounds for third-axis chords",
}
LOW = {"a": range(1, 4), "b": range(4, 10), "c": range(10, 12)}
CONDITIONS = {
    1: "scaled height of Y's witness <= .436",
    2: "the scaled height of V's original witness plus 2/27 of its scaled horizontal norm <= .4152",
    3: "J_Y(.75)",
    4: "J_Y(1.40), J_V(1.29)",
    5: "J_Y(1.90), J_V(.67)",
    6: "J_Y(2.50), J_V(.38)",
    7: "J_Y(3), J_V(.15)",
    8: "sign bound T=(b-c)k on PP, use row 2 on PN",
    9: "sign bound T=0 on PN, use the common PP bounds",
    10: "J_Y(8), scaled height of V's witness <= .4152",
    11: "horizontal norm of Y's witness <= .2, same cap on V as row 10",
}
# Each pair gives the role and the actual first endpoint.
ROLES = {
    "X": (("Free", "U"), ("Ordered", "X"), ("Gap", "X")),
    "U": (("Free", "X"), ("Ordered", "U"), ("Gap", "U")),
    "MX": (("Mean", "X"), ("Swapped", "U")),
    "MU": (("Swapped", "X"), ("Mean", "U")),
}
SPLITS = {
    ("U", "2", "Freen"): (0, 375000, 379000, 386000, 570000),
    ("U", "2", "Orderedp"): (0, 430000, 450000, 496000, 570000),
}
STAGES = {
    "base": "Local negative-end tests for TABLE",
    "rates0": "Local tests at even zero-based indices of POLE followed by HOT",
    "rates1": "Local tests at odd zero-based indices of POLE followed by HOT",
    "axis": "Near-axis pair selection, 0 <= i <= .565",
    "low": "Remaining pair selection, 0 <= i <= .420",
    "mid": "Remaining pair selection, .420 <= i <= .450",
    "high": "Remaining pair selection, .450 <= i <= .565",
}
SIZES = {"TABLE": 27, "POLE": 2, "HOT": 1062}
SAMPLE_NODES = {"TABLE.27": 733, "POLE.2": 1591, "HOT.5": 477, "HOT.1062": 309}
SAMPLE = ("low.9.U", "high.MX.1.Swappedn0", *SAMPLE_NODES)


@dataclass(frozen=True)
class Task:
    key: str
    program: str
    args: tuple
    step: str
    lines: tuple = ()
    prefix: str = ""  # Single aligned rows return a node count after this prefix.


def plan():
    # Build all argument lists independently of the stored output.
    tasks = {}
    rows = {}
    lists = {}
    data = (ROOT / "chords.json").read_text(encoding="ascii")
    if sha256(data.encode("ascii")).hexdigest() != EXPECTED:
        raise ValueError("Unexpected chords.json. Check the reference output file.")
    reference = json.loads(data)

    def add(program, args, step):
        key = ".".join((program, *args))
        lines = tuple(reference[key])
        assert key not in tasks and lines and all(lines)
        tasks[key] = Task(key, program, args, step, lines)
        return tasks[key]

    for name, step in SINGLE.items():
        add(name, (), step)

    for batch, indices in LOW.items():
        task = add("low", (batch,), f"Low score, rows {indices.start} to {indices.stop-1}, both first endpoints")
        assert len(task.lines) == 2 * len(indices)
        for i in indices:
            for side, end in ((-1, "X"), (1, "U")):
                key = f"low.{i}.{end}"
                line, = (s for s in task.lines if s.startswith(f"{i} {side} "))
                _, _, pp, pn, status = line.split()
                assert status == "PASS" and (pp == "0") == (i in (1, 3, 9, 11))
                assert (pn == "0") == (i == 8)
                step = (f"Low score, batch {batch}, row {i}, first endpoint {end} (side {side}). "
                        f"Use {CONDITIONS[i]}. Counts are PP then PN. Zero means a skipped comparison.")
                rows[key] = Task(key, "low", ("row", str(i), end), step, (line,))

    for slot, roles in ROLES.items():
        for group in ("1", "2"):
            keys = []
            for role, end in roles:
                for suffix, kind, other in (("p", "PP", "V"), ("n", "PN", "Y")):
                    cuts = SPLITS.get((slot, group, role + suffix), (0, 570000))
                    for left, right in zip(cuts, cuts[1:]):
                        job = f"{role}{suffix}{left}"
                        keys.append(job)
                        cap = "Y" if group == "1" else "V"
                        step = (f"High score, column {slot}, group {group} (cap on {cap}). "
                                f"{role}, {kind}, endpoints {end} and {other}, "
                                f"first a in [{left},{right}]/1000000.")
                        task = add("high", (slot, group, job), step)
                        assert len(task.lines) == 1 and task.lines[0].startswith(f"{slot} {group} {job} ")
                        rows[task.key] = task
            lists[slot, group] = tuple(keys)
        kind = "reduced PP and zero-bound PN" if slot in ("X", "U") else "reduced PP"
        task = add("high", (slot, "3", "sign"),
                   f"High score, column {slot}. Combined sign tests for {kind}.")
        assert len(task.lines) == 1 and task.lines[0].startswith(f"{slot} sign ")
        rows[task.key] = task

    for stage, step in STAGES.items():
        add("aligned", (stage,), step)
    assert list(tasks) == list(reference) and len(tasks) == 71
    assert sum(len(t.lines) for t in tasks.values()) == 162
    assert len(lists) == 8 and sum(map(len, lists.values())) == 46 and len(rows) == 72
    return tasks, rows, lists


def tables():
    # Only used for inspection. The actual tests read their own compiled constants.
    src = (SRC / "aligned.rs").read_text(encoding="ascii")
    arrays = {}
    for label, size in SIZES.items():
        width = 7 if label == "TABLE" else 9
        pattern = rf"const {label}:&\[\[Z;{width}\]\]=&(\[[^;]+\]);"
        body, = re.findall(pattern, src)
        values = json.loads(re.sub(r",\s*\]$", "]", body))
        assert len(values) == size
        assert all(len(v) == width and all(type(x) is int for x in v) for v in values)
        arrays[label] = values
    index, = re.findall(r"const INDEX:\[usize;25\]=(\[[^;]+\]);", src)
    cuts = json.loads(index)
    assert len(cuts) == 25 and cuts[0] == 0 and cuts[-2:] == [1062, 1062]
    for j, (a, b) in enumerate(zip(cuts, cuts[1:])):
        assert a <= b
        assert all(v[1:3] == [385+5*j, 390+5*j] for v in arrays["HOT"][a:b])
    return arrays


def table_row(key, arrays):
    label, number = key.split(".")
    i = int(number) - 1
    assert 0 <= i < SIZES[label] and str(i+1) == number
    values = arrays[label][i]
    if label == "TABLE":
        stage = "base"
        fields = "tau L W E kappa lambda beta"
        role = "Two-witness row." if values[2] else "Tail row. W=0 is a tag. Only tau and L apply."
        test = "check"
    else:
        stage = "rates" + str((i + (SIZES["POLE"] if label == "HOT" else 0)) % 2)
        fields = "tau L W E kappa s C1 C3 C2"
        test = "triple"
        if label == "POLE":
            role = "Near-axis row. C3=0 is a tag."
        else:
            role = "Upper row. C1=1300 is a tag." if values[6] == 1300 else "Ordinary row."
            role += f" Use the closure [{values[1]},{values[2]}]/1000 of the M interval."
    params = " ".join(f"{name}={v}" for name, v in zip(fields.split(), values))
    step = (f"{label} row {number} of {SIZES[label]} (Rust index {i}). {role}\n"
            f"Parameters in thousandths: {params}\n"
            f"Local negative-end test {test} in aligned.{stage}. Pair selection is separate.")
    prefix = f"row {label} {number} {values} PASS nodes "
    lines = (prefix + str(SAMPLE_NODES[key]),) if key in SAMPLE_NODES else ()
    return Task(key, "aligned", ("row", label, number), step, lines, prefix)


def build(program, directory):
    if program in ("transfer", "gates"):
        return (sys.executable, "-IBS", "-X", "utf8", SRC / (program + ".py"))
    binary = directory / (program + (".exe" if os.name == "nt" else ""))
    flags = ["--edition=2021", "-C", "overflow-checks=yes"]
    if program != "aligned":
        flags += ["-C", "codegen-units=1"]
    flags += ["-C", "opt-level=2"] if program in ("pairing", "low", "high") else ["-O"]
    subprocess.run(["rustc", *flags, SRC / (program + ".rs"), "-o", binary],
                   cwd=directory, check=True)
    return (binary,)


def verify(command, task, directory):
    output = subprocess.check_output((*command, *task.args), cwd=directory)
    actual = tuple(output.decode("ascii").splitlines())
    if task.lines:
        valid = actual == task.lines
    else:
        valid = (bool(task.prefix) and len(actual) == 1 and
                 re.fullmatch(re.escape(task.prefix) + r"[1-9][0-9]*", actual[0]))
    if not valid:
        raise ValueError(f"{task.key} output mismatch. Expected {task.lines or task.prefix}, got {actual}")
    return actual


def replay(selected, lists, workers, full):
    assert selected
    names = list(dict.fromkeys(t.program for t in selected))
    print(f"Python {sys.version.split()[0]}, assertions on. Workers {workers}.", flush=True)
    if any(n not in ("transfer", "gates") for n in names):
        print(subprocess.check_output(["rustc", "--version"], text=True).strip(), flush=True)
    with TemporaryDirectory(prefix="chords-") as tmp, ThreadPoolExecutor(max_workers=workers) as pool:
        directory = Path(tmp).resolve()
        commands = dict(zip(names, pool.map(lambda n: build(n, directory), names)))
        if "high" in commands:
            # List mode is a separate inventory check. It proves no inequality.
            for (slot, group), expected in lists.items():
                task = Task(f"high.{slot}.{group}.list", "high", (slot, group, "list"), "", expected)
                verify(commands["high"], task, directory)
            print("Inventory matched 8 lists and 46 keys.", flush=True)

        def run(task):
            return verify(commands[task.program], task, directory)

        count = 0
        for task, lines in zip(selected, pool.map(run, selected)):
            print(f"[{task.key}] {task.step}", *lines, sep="\n", flush=True)
            count += len(lines)
    if full:
        assert len(names) == 14 and len(selected) == 71 and count == 162
        print("Full replay passed. Matched 162 lines from 71 runs of 14 programs.")
    else:
        print(f"Partial replay passed. {len(selected)} selected runs, {count} lines. No full coverage claim.")


def main():
    p = argparse.ArgumentParser(description=__doc__ + " Default: run all checks serially.", allow_abbrev=False)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--sample", action="count", help="run six small, independent row tests")
    mode.add_argument("--list", action="count", help="list groups and row keys without running tests")
    mode.add_argument("--show", action="append", metavar="ROW", help="describe one row without running it")
    mode.add_argument("--group", action="append", metavar="KEY", help="run one group, e.g. low.a or aligned.axis")
    mode.add_argument("--row", action="append", metavar="ROW", help="run one row, e.g. HOT.5 or low.8.U")
    p.add_argument("--workers", action="append", choices=("1", "2"), help="concurrent jobs, default 1")
    args = p.parse_args()
    if any(len(x or []) > 1 for x in (args.workers, args.group, args.row, args.show)) or (
            (args.sample or 0) > 1 or (args.list or 0) > 1):
        p.error("use each option at most once")
    tasks, rows, lists = plan()
    groups = {**SINGLE, "low": "Low score", "high": "High score", "aligned": "Aligned negative endpoints"}
    for key, task in tasks.items():
        if task.program in ("low", "aligned"):
            groups[key] = task.step
    for slot in ROLES:
        groups[f"high.{slot}"] = f"Column {slot}, both cap groups and sign tests"
        for group in ("1", "2"):
            groups[f"high.{slot}.{group}"] = f"Column {slot}, cap group {group}"
    if args.list:
        print("Inventory only. Groups for --group")
        for key, desc in groups.items():
            print(f"  {key}  {desc}")
        print("Rows for --show or --row")
        for key in rows:
            print(" ", key)
        for label, size in SIZES.items():
            print(f"  {label}.1 through {label}.{size} (one-based)")
        return

    def lookup(key):
        if key in rows:
            return rows[key]
        match = re.fullmatch(r"(TABLE|POLE|HOT)\.([1-9][0-9]{0,3})", key)
        if not match or int(match[2]) > SIZES[match[1]]:
            p.error(f"unknown row {key!r}. See --list")
        return table_row(key, tables())

    if args.show:
        task = lookup(args.show[0])
        print("Inspection only. No tests run.")
        print(task.step)
        print("Native command after compilation:", task.program, *task.args)
        if task.lines:
            print("Expected output:", *task.lines)
        else:
            print("The local test returns a positive node count. The reference gives only the stage total.")
        return
    if args.sample:
        selected = [lookup(k) for k in SAMPLE]
    elif args.row:
        selected = [lookup(args.row[0])]
    elif args.group:
        key = args.group[0]
        if key not in groups:
            p.error(f"unknown group {key!r}. See --list")
        selected = [v for k, v in tasks.items() if k == key or k.startswith(key + ".")]
    else:
        selected = list(tasks.values())
    if not selected:
        p.error("empty selection")
    full = not (args.sample or args.row or args.group)
    replay(selected, lists, int((args.workers or ["1"])[0]), full)


if __name__ == "__main__":
    main()
