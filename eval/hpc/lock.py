"""lock.py FILE...: ends with an error if one of these files is still locked.

The lock on sealed genomes for the scoring programs; env.sh holds the same for the scripts. Nothing that refrain made of a genome of
role sealed or sim_sealed (genomes.tsv) may be read before the file `frozen` beside this one names the commit of `refrain.version`,
nor if a file differs whose checksum stands in `frozen` (freeze.sh).
Files are known by where they lie (refrain/KEY/, mask/KEY/refrain.NAME/, clean/KEY.refrain.NAME) and arms by their names. A copy under
another name, or refrain started by hand, cannot be seen from here: this keeps from mistakes, not from intent."""
import functools, hashlib, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FREE = re.compile(r"(none|curated|truth|rm2\.s\d+(\.clean)?)(\.hints)?")          # arms made without refrain
FILE = re.compile(r"/(?:refrain/([^/]+)/|mask/([^/]+)/refrain\.|clean/([^/.]+)\.refrain\.)")


def word(f):
    if not os.path.exists(f"{HERE}/{f}"): return ""
    return next((l.split()[0] for l in open(f"{HERE}/{f}") if l.strip() and l[0] != "#"), "")


@functools.cache
def unchanged():
    L = [l.rstrip("\n").split("  ", 1) for l in open(HERE + "/frozen") if re.match(r"[0-9a-f]{64}  ", l)]; W = os.path.dirname(HERE)
    for s, f in L:
        if not os.path.exists(f"{W}/{f}") or hashlib.sha256(open(f"{W}/{f}", "rb").read()).hexdigest() != s: print(f, "is not that of the freeze", file=sys.stderr); return False
    return bool(L)


def locked(key):
    role = {l.split("\t")[0]: l.split("\t")[1] for l in open(HERE + "/genomes.tsv") if l[0] != "#"}.get(key, "")
    return role.endswith("sealed") and not (word("frozen") and word("frozen") == word("refrain.version") and unchanged())


def guard(paths=(), key=None, names=()):
    """ends the program if one of the files, or one of the arms of genome KEY, is still locked"""
    for p in paths:
        if not p or p == "-": continue
        for q in {os.path.abspath(p), os.path.realpath(p)}:
            for m in FILE.finditer(q):
                k = m[1] or m[2] or m[3]
                if locked(k): sys.exit(f"{k} is sealed and refrain is not frozen: {p} is not read")
    if key and locked(key):
        for n in names:
            if not FREE.fullmatch(n): sys.exit(f"{key} is sealed and refrain is not frozen: {n} is not scored")


if __name__ == "__main__": guard(sys.argv[1:])
