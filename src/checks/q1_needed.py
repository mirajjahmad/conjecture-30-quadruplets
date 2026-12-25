"""Follow-up to q1_power.py: sites needed for 80% power, and the class imbalance of quadruplets."""
import json, sys
from fsalign.analyse import fisher
from math import comb
d = json.load(open(sys.argv[1], encoding="utf-8")); W = d["windows"]["0.02"]
cdf = lambda k, n, p: sum(comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k + 1))
def need(p0, f):
    for n in range(5, 6000):
        k = -1
        while cdf(k + 1, n, p0) <= 0.05: k += 1
        if k >= 0 and cdf(k, n, p0 * f) >= 0.8: return n
for c in ("conserved", "dispensable"):
    p0 = W[c]["loss_rate"]
    print(c, "have", W[c]["n_quad"], "need", {f: need(p0, f) for f in (0.5, 0.25, 0.1, 0)})
print("P(no losses at all | ordinary rates) =", round((1 - W["conserved"]["loss_rate"])**W["conserved"]["n_quad"] * (1 - W["dispensable"]["loss_rate"])**W["dispensable"]["n_quad"], 3))
q, c = d["quad_sites"], d["ccn_sites"]
print("dispensable share: quad", q, "CCN", c, "Fisher p", round(fisher(q["dispensable"], q["conserved"], c["dispensable"], c["conserved"]), 4),
      "| controls", round(W["dispensable"]["control_sites"] / (W["dispensable"]["control_sites"] + W["conserved"]["control_sites"]), 3))
