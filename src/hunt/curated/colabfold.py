"""Search the ColabFold environmental protein set (BFD/MGnify + MetaEuk + SMAG + TOPAZ + MGV + GPD + MetaClust2) through its public MMseqs2 server.
Out: data/hunt/curated/colabfold/QUERY.{uniref,env}.a3m and hits.faa (unaligned, as header SRC__QUERY__id)."""
import io, json, os, re, tarfile, time, urllib.parse, urllib.request
H = "https://api.colabfold.com/"; D = "data/hunt/curated/colabfold/"; os.makedirs(D, exist_ok=True); UA = {"User-Agent": "python-urllib"}
def go(u, d=None): return urllib.request.urlopen(urllib.request.Request(H + u, data=urllib.parse.urlencode(d).encode() if d else None, headers=UA), timeout=120).read()
Q = {}
for x in open("data/hunt/near.faa").read().split(">")[1:]:
    h, s = x.split("\n")[:2]; c, t, g, n = h.split("|")
    if g in ("cox1", "cob", "cox3", "nad1", "nad4", "nad5", "cox2", "nad2", "atp6") and (t, g) not in Q and len(s) > 100 and (c == "SP" or (t, g) in (("relA", "cob"), ("c1509", "cox1"), ("relA", "nad5"))): Q[t, g] = s
for (t, g), s in Q.items():
    n = f"{t}_{g}"
    if os.path.exists(D + n + ".env.a3m"): continue
    r = json.loads(go("ticket/msa", {"q": f">101\n{s}\n", "mode": "env"})); i = r.get("id")
    while r["status"] in ("PENDING", "RUNNING", "UNKNOWN", "RATELIMIT"):
        time.sleep(20)
        r = json.loads(go("ticket/msa", {"q": f">101\n{s}\n", "mode": "env"})) if r["status"] == "RATELIMIT" else json.loads(go("ticket/" + i)); i = r.get("id", i)
    if r["status"] != "COMPLETE": print(n, r); continue
    t_ = tarfile.open(fileobj=io.BytesIO(go("result/download/" + i)))
    for m in t_.getnames():
        k = "uniref" if m.startswith("uniref") else "env" if "envdb" in m or "bfd" in m else None
        if k: open(D + f"{n}.{k}.a3m", "wb").write(t_.extractfile(m).read())
    print(n, len(s), {k: open(D + f"{n}.{k}.a3m").read().count(">") for k in ("uniref", "env") if os.path.exists(D + f"{n}.{k}.a3m")}, t_.getnames(), flush=True)
seen = set()
with open(D + "hits.faa", "w", newline="\n") as f:
    for a in sorted(os.listdir(D)):
        if a.endswith(".a3m"):
            for x in open(D + a).read().replace("\0", "").split(">")[1:]:
                h, *s = x.split("\n"); s = "".join(s).replace("-", "").upper(); i = h.split()[0]
                if i != "101" and (i, s) not in seen: seen.add((i, s)); f.write(f">{a[:-4]}__{i}\n{s}\n")
print(len(seen), "distinct hit sequences")
