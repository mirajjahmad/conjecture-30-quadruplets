"""Search the committed species-2 contig alone (does the MMseqs2 invocation work?)."""
import importlib.util, os
sp = importlib.util.spec_from_file_location("s", os.path.join(os.path.dirname(__file__), "02_screen.py"))
s = importlib.util.module_from_spec(sp); sp.loader.exec_module(s)
os.makedirs(s.OUT, exist_ok=True)
s.search("data/SRR12108688_276365.fa", s.OUT + "/smoke.tsv", s.OUT + "/tmp_smoke")
print(open(s.OUT + "/smoke.tsv").read())
