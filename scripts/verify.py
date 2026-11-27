"""Run every verification script in results/*/verification/.

    python scripts/verify.py           # everything
    python scripts/verify.py --quick   # skip scripts marked with a "# verify: slow" line

sepbound.py-style helper modules are run too; they check themselves under __main__.
Exits non-zero if any script fails.
"""
import pathlib
import subprocess
import sys
import time

root = pathlib.Path(__file__).resolve().parent.parent
quick = "--quick" in sys.argv[1:]
failed, ran, skipped = [], 0, 0

for script in sorted(root.glob("results/*/verification/*.py")):
    name = script.relative_to(root).as_posix()
    if quick and "# verify: slow" in script.read_text(encoding="utf-8"):
        print(f"skip  {name} (slow)")
        skipped += 1
        continue
    start = time.time()
    proc = subprocess.run([sys.executable, script.name], cwd=script.parent,
                          capture_output=True, text=True)
    ran += 1
    status = "ok   " if proc.returncode == 0 else "FAIL "
    print(f"{status} {name} ({time.time() - start:.0f}s)")
    if proc.returncode != 0:
        failed.append(name)
        print(proc.stdout[-3000:])
        print(proc.stderr[-3000:])

print(f"\n{ran} ran, {skipped} skipped, {len(failed)} failed")
sys.exit(1 if failed else 0)
