# Regenerate MANIFEST.sha256 over every file of the deposit.
#
# The manifest had gone stale: two files were absent from it and four digests no longer
# matched, which run_verification.sh reported as CHANGED on every run. It had been built
# by hand, so nothing kept it in step with the deposit. It is built by this script now,
# and the script is itself in the manifest.
#
# Run it last, after every result file is final, and commit the manifest with them.
import hashlib, io, os, sys

SKIP_DIRS = {".git", "__pycache__", ".ipynb_checkpoints"}
SELF = "MANIFEST.sha256"

def digest(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)

# The deposit is what git would carry, which is tracked files together with untracked
# ones that are not ignored, since result files and figures are often written before
# they are added. A plain directory walk is wrong here: it picks up ignored caches and
# anything left lying in the tree. The walk is kept only as a fallback for a copy of the
# deposit that has no git history, such as an unpacked archive.
files = None
try:
    import subprocess
    out = subprocess.run(["git", "ls-files", "-c", "-o", "--exclude-standard"],
                         capture_output=True, text=True, check=True).stdout
    files = sorted({l for l in out.split("\n") if l and l != SELF})
except Exception as e:
    print("git listing unavailable (%s), falling back to a directory walk" % e.__class__.__name__)
if not files:
    files = []
    for root, dirs, names in os.walk("."):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for n in sorted(names):
            rel = os.path.relpath(os.path.join(root, n), ".").replace(os.sep, "/")
            if rel == SELF: continue
            files.append(rel)
    files.sort()
# Files git still tracks that are no longer on disk are pending deletions, usually a
# rename that has not been staged. They are not part of the deposit and are reported so
# that the staging step is not forgotten.
pending = [f for f in files if not os.path.exists(f)]
files = [f for f in files if os.path.exists(f)]
if pending:
    print("tracked but absent, pending a staged deletion: %d" % len(pending))
    for f in pending: print("     ", f)
new = {f: digest(f) for f in files}

old = {}
if os.path.exists(SELF):
    for line in io.open(SELF, encoding="utf8"):
        if "  " in line:
            h, rel = line.rstrip("\n").split("  ", 1); old[rel] = h
added = [f for f in new if f not in old]
removed = [f for f in old if f not in new]
changed = [f for f in new if f in old and new[f] != old[f]]

io.open(SELF, "w", encoding="utf8").write("".join("%s  %s\n" % (new[f], f) for f in files))
print("manifest written: %d files (was %d)" % (len(new), len(old)))
for lab, lst in (("added", added), ("removed", removed), ("changed", changed)):
    print("  %-8s %d" % (lab, len(lst)))
    for f in sorted(lst)[:25]: print("     ", f)
    if len(lst) > 25: print("      ... and %d more" % (len(lst) - 25))
