"""Reproduce the interval tests in Choosing a tetrahedral fan (Python 3.10+)."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent / "events"


def run(*args):
    subprocess.run(args, check=True)


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    if len(sys.argv) != 1:
        raise SystemExit("Usage: python -B replay_events.py")
    with TemporaryDirectory(prefix="fan-check-") as folder:
        for source in ("base.py", "fifth.py", "transfers.py", "axes.rs",
                       "mixed.rs", "pairs.rs", "last.rs"):
            print(source, flush=True)
            path = HERE / source
            if source.endswith(".py"):
                run(sys.executable, "-IBS", path)
            else:
                binary = Path(folder) / (path.stem + (".exe" if os.name == "nt" else ""))
                run("rustc", "--edition=2021", "-C", "opt-level=2", "-C",
                    "codegen-units=1", "-C", "overflow-checks=yes", path, "-o", binary)
                if source == "pairs.rs":
                    for part in ("basic", "A", "B", "sign"):
                        run(binary, part)
                else:
                    run(binary)
    print("All seven programs passed.")


if __name__ == "__main__":
    main()
