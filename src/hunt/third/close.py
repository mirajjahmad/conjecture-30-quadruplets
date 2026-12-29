"""Raw reads of SRR6854600 that are truly close to species 1/2: proline sites.

Takes reads whose best protein hit is species 1/2 (>=80% over >=18 aa, both mates),
aligns their DNA (sites.py) and keeps those >=85% identical over >=60 nt.
Reports distinct sites, so many reads over one site count once.
"""
import collections, re, subprocess, sys
D = "data/hunt/third/"
R = {}
for m in "12":
    for l in open(f"{D}r{m}.tsv"):
        f = l.rstrip("\n").split("\t")
        if f[1].startswith("SP") and float(f[2]) >= 80 and int(f[3]) >= 18:
            R[f"{f[0]}/{m}"] = f[10]
open(D + "near.fa", "w", newline="\n").writelines(f">{k}\n{s}\n" for k, s in R.items())
out = subprocess.run([sys.executable, "src/hunt/third/sites.py", D + "near.fa"],
                     capture_output=True, text=True, encoding="utf-8", check=True).stdout
ok, name, sites, n = False, "", collections.defaultdict(list), 0
for l in out.splitlines():
    m = re.search(r"identity ([\d.]+) over (\d+)", l)
    if m:
        ok = float(m[1]) >= .85 and int(m[2]) >= 60
        n += ok; name = l.split()[0]
    elif ok and (" QUAD " in l or " CCN " in l):
        # key on gene + reference unit and flanks, ignoring which species was the reference
        ref, third = l.split("|")[0], l.split("third")[-1].split()
        kind = "QUAD" if " QUAD " in l else "CCN"
        sites[kind, l.split()[0], " ".join(ref.split()[-3:])].append((" ".join(third), name))
print(len(R), "candidate reads;", n, "truly close")
tot = collections.Counter()
for k, v in sorted(sites.items()):
    units = collections.Counter(len(t.split()[1]) for t, _ in v)
    tot[k[0], max(units, key=units.get)] += 1
    print(k[0], k[1], k[2], "->", dict(collections.Counter(t for t, _ in v)))
print("distinct sites (kind, length in third organism):", dict(tot))
