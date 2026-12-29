import re
from common import *
O = "data/hunt/place2/all"
iq(["-s", O + ".fa", "-p", O + ".nex", "-m", "MFP", "-mset", "LG,mtZOA,cpREV", "-B", "1000", "-alrt", "1000"], O + ".lgp", 8)
print(re.sub(r":[\d.e-]+", "", open(O + ".lgp.treefile").read()))
