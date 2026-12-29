"""Tree step 3b: runs added after the first tree showed that the order among Florida tips is weakly supported.
only_X: Florida tip X alone with species 1/2 and all references, so other fragments cannot blur its position.
Also the only_relA_core / only_c1590 / drop_small / drop_c4646 matrices under LG+C20+F+G (PMSF)."""
from concurrent.futures import ThreadPoolExecutor
from common import *
R = D + "/run/"; SUP = ["-B", "1000", "-alrt", "1000"]
if __name__ == "__main__":
    A = fa(R + "main.fa"); jobs = []
    MF = ["-m", "MFP+MERGE", "-rclusterf", "10", "-mset", "LG,WAG,JTT,VT,cpREV,mtREV,mtZOA,mtMet,mtInv,mtVer,mtART"]
    for x in FLORIDA:
        n = "only_" + x; wfa(R + n + ".fa", {t: s for t, s in A.items() if t == x or t not in FLORIDA})
        open(R + n + ".nex", "w", newline="\n").write(open(R + "main.nex").read())
        jobs.append((["-s", R + n + ".fa", "-p", R + n + ".nex", *MF, *SUP], R + n, 6))
    c20 = [(["-s", R + n + ".fa", "-m", "LG+C20+F+G", "-ft", R + n + ".treefile", *SUP], R + n + "_c20", 8) for n in ("only_relA_core", "only_c1590", "drop_small", "drop_c4646")]
    def go(j):
        iq(*j); print("done", j[1], flush=True)
    with ThreadPoolExecutor(4) as ex: list(ex.map(go, jobs)); list(ex.map(go, c20))
