"""Tree step 3: all ML trees. Main = partitioned ModelFinder with merging, edge-proportional (-p), 1000 UFBoot + 1000 SH-aLRT."""
import sys
from concurrent.futures import ThreadPoolExecutor
from common import *
R = D + "/run/"; SUP = ["-B", "1000", "-alrt", "1000"]
MSET = "LG,WAG,JTT,VT,cpREV,mtREV,mtZOA,mtMet,mtInv,mtVer,mtART"
MF = ["-m", "MFP+MERGE", "-rclusterf", "10", "-mset", MSET]

if __name__ == "__main__":
    iq(["-s", R + "main.fa", "-p", R + "main.nex", *MF, *SUP], R + "main", 14)
    print("main done", flush=True)
    jobs = []
    for g in ("cox1", "cob", "nad1", "nad5", "cox3"):
        jobs.append((["-s", R + f"gene_{g}.fa", "-m", "MFP", "-mset", MSET, *SUP], R + "gene_" + g, 4))
    for n in ["mask", "long", "drop_all_florida", "drop_small"] + ["drop_" + t for t in FLORIDA]:
        jobs.append((["-s", R + n + ".fa", "-p", R + n + ".nex", *MF, *SUP], R + n, 6))
    # Unpartitioned, site-heterogeneous: LG+C20+F+G as PMSF (site profiles from the partitioned ML tree as guide). A full
    # mixture search ran at over a minute per iteration here; the full mixture is used for the AU tests (04) instead.
    het = [(["-s", R + n + ".fa", "-m", "LG+C20+F+G", "-ft", R + n + ".treefile", *SUP], R + n + "_c20", 12) for n in ("main", "mask")]
    het.append((["-s", R + "main.fa", "-m", "LG4X", *SUP], R + "main_lg4x", 6))
    def go(j):
        try: iq(*j); print("done", j[1], flush=True)
        except Exception as e: print("FAILED", e, flush=True)
    with ThreadPoolExecutor(4) as ex: list(ex.map(go, jobs))
    with ThreadPoolExecutor(2) as ex: list(ex.map(go, het))
