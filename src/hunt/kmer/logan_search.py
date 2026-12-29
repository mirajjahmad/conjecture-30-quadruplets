"""Scripted Logan-Search client (Dash callbacks behind https://logan-search.org/dashboard).
usage: logan_search.py submit QUERY [...]   (submit, wait, download, next)  |  logan_search.py fetch QUERY [...]
Service limits respected: one sequence <= 2.5 kb per submission, <= 10 submissions per rolling 24 h (one fixed user id, local ledger),
threshold >= 0.25, max 20,000 hits. No email is sent. State: data/hunt/kmer/logan/ledger.json; raw callback replies kept beside it."""
import io, json, os, re, sys, time, urllib.parse, urllib.request, urllib.error, zipfile
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")); os.chdir(ROOT)
B = "https://logan-search.org"; D = "data/hunt/kmer/logan"; LED = f"{D}/ledger.json"
UA = {"User-Agent": "Mozilla/5.0 (research script)", "Content-Type": "application/json"}
THR = 0.25


def http(path, payload=None, raw=False):
    r = urllib.request.Request(B + path, None if payload is None else json.dumps(payload).encode(), UA)
    with urllib.request.urlopen(r, timeout=180) as f: b = f.read()
    return b if raw else json.loads(b or b"null")


def ident(s): return json.loads(s) if isinstance(s, str) and s.startswith("{") else s


def call(dep, values, changed):
    """Fire one Dash callback. values: {(id string, property): value}."""
    outs = [o.rsplit(".", 1) for o in dep["output"].strip(".").split("...")]
    f = lambda L: [{"id": ident(x["id"]), "property": x["property"], "value": values.get((x["id"], x["property"]))} for x in L]
    o = [{"id": ident(i), "property": p} for i, p in outs]
    p = {"output": dep["output"], "outputs": o if dep["output"].startswith("..") else o[0], "inputs": f(dep["inputs"]), "state": f(dep["state"]), "changedPropIds": [changed]}
    r = http("/_dash-update-component", p); job = {k: r[k] for k in ("cacheKey", "job") if k in r}
    while job and "response" not in r:  # background callback: poll the same job
        time.sleep(2); r = http("/_dash-update-component?" + urllib.parse.urlencode(job), p)
        if not r or set(r) <= {"multi"}: break
    return r or {}


def find(deps, inp, out): return next(c for c in deps if any(i["id"] == inp for i in c["inputs"]) and out in c["output"])


def led(): return json.load(open(LED)) if os.path.exists(LED) else {"uuid": "", "subs": []}
def save(L): json.dump(L, open(LED, "w"), indent=1)


def submit(name):
    L = led(); recent = [s for s in L["subs"] if time.time() - s["t"] < 86400]
    if len(recent) >= 10: sys.exit("quota: 10 submissions in the last 24 h, stopping")
    deps = http("/_dash-dependencies"); fa = open(f"data/hunt/kmer/queries/{name}.fa").read()
    page = call(find(deps, "_pages_location", "_pages_content"), {("_pages_location", "pathname"): "/dashboard", ("_pages_location", "search"): ""}, "_pages_location.pathname")
    opts = None
    def walk(x):
        nonlocal opts
        if isinstance(x, dict):
            if x.get("id") == {"type": "kmviz-store", "index": "options"}: opts = x["data"]
            for v in x.values(): walk(v)
        elif isinstance(x, list):
            for v in x: walk(v)
    walk(page); opts["Logan"]["Threshold"] = THR
    SEQ = '{"index":"sequences","type":"kmviz-store"}'; OPT = '{"index":"options","type":"kmviz-store"}'
    r1 = call(find(deps, "kmviz-input-text-button", SEQ), {("kmviz-input-text-button", "n_clicks"): 1, ('{"index":"text","type":"kmviz-input"}', "value"): fa}, "kmviz-input-text-button.n_clicks")
    json.dump(r1, open(f"{D}/{name}.1_load.json", "w"), indent=1); seqs = next(v["data"] for k, v in r1["response"].items() if "sequences" in k)
    r2 = call(find(deps, "kmviz-submit-button", "current-query"), {("kmviz-submit-button", "n_clicks"): 1, (SEQ, "data"): seqs, (OPT, "data"): opts}, "kmviz-submit-button.n_clicks")
    json.dump(r2, open(f"{D}/{name}.2_submit.json", "w"), indent=1); cq = r2["response"]["current-query"]["data"]
    L["subs"].append({"query": name, "t": time.time(), "iso": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "id": cq, "threshold": THR, "groups": len(opts["Logan"]["Groups"])}); save(L)
    r3 = call(find(deps, "current-query", "user-uuid"), {("current-query", "data"): cq, (SEQ, "data"): seqs, (OPT, "data"): opts, ('{"index":"db","type":"kmviz-input"}', "value"): ["Logan"], ("user-uuid", "data"): L["uuid"]}, "current-query.data")
    json.dump(r3, open(f"{D}/{name}.3_run.json", "w"), indent=1); u = r3.get("response", {}).get("user-uuid", {}).get("data")
    if u: L["uuid"] = u; save(L)
    print("submitted", name, cq, json.dumps(r3)[:400], flush=True)


def status(sid, deps):
    r = json.dumps(call(find(deps, "current-query", "kmviz-side-div"), {("current-query", "data"): sid, ("user-sessions", "data"): []}, "current-query.data"))
    b = re.search(r'"children": "([^"]*)", "id": \{"type": "display-progress-badge"', r); m = re.findall(r'"children": "([^"]*)"', r)
    return (b.group(1) if b else "?") + " | " + (m[-1].encode().decode("unicode_escape") if m else r[:200])


def wait(name, limit=5400):
    """Poll once every 30 s; when ready, download the result ZIP and unpack it to data/hunt/kmer/logan/QUERY/."""
    s = [x for x in led()["subs"] if x["query"] == name][-1]; deps = http("/_dash-dependencies"); t = time.time(); last = ""
    while time.time() - t < limit:
        st = status(s["id"], deps); k = st.split("|")[0].strip()
        if k != last: print(name, st, flush=True); last = k
        if k.lower() != "running":
            open(f"{D}/{name}.status", "w", encoding="utf-8").write(st + "\n")
            if "No match found" in st: return True  # the site labels a search with zero hits "Failed | No match found."
            try: z = http("/api/download/" + s["id"], raw=True)
            except urllib.error.HTTPError as e: print(name, "download", e.code, e.read()[:200], flush=True); return False
            open(f"{D}/{name}.zip", "wb").write(z); zipfile.ZipFile(io.BytesIO(z)).extractall(f"{D}/{name}")
            print(name, "saved", len(z), "bytes:", zipfile.ZipFile(io.BytesIO(z)).namelist(), flush=True); return True
        time.sleep(30)
    print(name, "timed out waiting", flush=True); return False


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    for q in sys.argv[2:]:  # one at a time: submit, wait, download, next
        if sys.argv[1] == "submit": submit(q)
        if not wait(q): break
