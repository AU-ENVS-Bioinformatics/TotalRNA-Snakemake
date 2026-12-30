"""Audit Kraken library mapping and full-reference self-classifications."""
import sys
from pathlib import Path
from collections import Counter


def check(ok, reason):
    if not ok:
        raise SystemExit("FAIL: " + reason)


db = Path(sys.argv[1])
parents = {}
for line in (db / "taxonomy/nodes.dmp").open():
    tid, parent = line.split("|")[:2]
    parents[tid.strip()] = parent.strip()

expected = {}
with (db / "seqid2taxid.tsv").open() as handle:
    next(handle)
    for line in handle:
        sid, tid, _ = line.rstrip().split("\t")
        expected[sid + "|kraken:taxid|" + tid] = tid

unseen = set(expected)
for row in (db / "seqid2taxid.map").open():
    key, tid = row.split()
    check(key in unseen and expected[key] == tid, "Kraken library mapping " + key)
    unseen.remove(key)
check(not unseen, "incomplete Kraken library")
ranks = set()
for row in (db / "kraken2_inspect.txt").open():
    cols = row.rstrip().split("\t")
    check(len(cols) >= 6 and cols[4] in parents, "unexpected inspect record")
    ranks.add(cols[3])
check({"R", "G", "S"} <= ranks, "missing root/genus/species in inspect")
counts = Counter()
for row in sys.stdin:
    status, key, observed, *_ = row.split("\t")
    check(key in expected, "unknown or repeated sequence " + key)
    tid = expected.pop(key)
    if status == "U":
        check(observed == "0", "invalid unclassified ID")
        counts["unclassified"] += 1
        continue
    check(status == "C" and observed in parents, "unknown taxid " + observed)
    if tid == observed:
        counts["exact"] += 1
        continue
    while tid != "1" and tid != observed:
        tid = parents[tid]
    counts["ancestor" if tid == observed else "discordant"] += 1
check(not expected, "incomplete Kraken output")
check(counts["exact"] > 0, "no exact hits")
print("category\tsequences")
for category in ("exact", "ancestor", "discordant", "unclassified"):
    print(category, counts[category], sep="\t")
