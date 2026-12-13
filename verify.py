"""Verify the archive, aggregate the exported cut data and repeat the calculations."""
import csv
import hashlib
import subprocess
import sys
import tempfile
from decimal import Decimal as D, getcontext
from pathlib import Path

root = Path(__file__).resolve().parent
data = root / "data"
getcontext().prec = 64
pi = D("3.14159265358979323846264338327950288419716939937510582")

def check(condition, message):
    if not condition:
        raise ValueError(message)

def records(name):
    with (data/name).open(encoding="ascii",newline="") as stream:
        yield from csv.DictReader(stream)

def manifest():
    lines = (root / "SHA256SUMS.txt").read_text(encoding="ascii").splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        check(hashlib.sha256((root/name).read_bytes()).hexdigest() == digest,
              "Checksum mismatch in "+name)
    print("Checksums matched for",len(lines),"files.",flush=True)

def totals():
    cases = {p["id"]:p for p in records("polygons.csv")}
    vertices = {key:[] for key in cases}
    for v in records("vertices.csv"):
        arr = vertices[v["id"]]
        check(int(v["index"])==len(arr), "Invalid vertex order")
        arr.append(D(v["probability"]))
    prefix = {}
    for key, arr in vertices.items():
        check(len(arr)==int(cases[key]["vertices"]), "Wrong vertex count")
        prefix[key]=[D(0)]
        for p in arr:
            prefix[key].append(prefix[key][-1]+p)
        check(abs(prefix[key][-1]-1)<D("1e-46"),"Probability mismatch")
    mass = {key:D(0) for key in cases}
    entropy = mass.copy()
    counts = {key:0 for key in cases}
    for cut in records("cuts.csv"):
        key=cut["id"]
        i,j=int(cut["i"]),int(cut["j"])
        n=len(vertices[key])
        check(0<=i<j<n and counts[key]==i*(2*n-i-1)//2+j-i-1,
              "Missing or out-of-order cut in "+key)
        counts[key]+=1
        check(abs(prefix[key][j]-prefix[key][i]-D(cut["probability"]))<D("1e-46"),
              "Cut probability mismatch in "+key)
        w=D(cut["mass"])
        mass[key]+=w
        entropy[key]+=w*D(cut["entropy_bits"])
    for key,p in cases.items():
        n=len(vertices[key])
        check(counts[key]==n*(n-1)//2, "Cut count mismatch")
        check(abs(mass[key]-pi)<D("1e-46"),"Line mass mismatch in "+key)
        check(abs(entropy[key]-D(p["N"]))<D("1e-46"),"Entropy mismatch in "+key)
    check((len(cases),sum(map(len,vertices.values())),sum(counts.values()))==
          (39,2620,139764), "Unexpected number of records")
    print("Verified 39 polygons, 2620 vertices and 139764 cut contributions.",flush=True)

def repeat():
    with tempfile.TemporaryDirectory() as work:
        result=subprocess.run([sys.executable,"-B",str(root/"experiments.py"),
                               "--out",work],check=True,capture_output=True,text=True)
        for f in data.glob("*.csv"):
            check((Path(work)/f.name).read_bytes()==f.read_bytes(),
                  "Recomputed file differs from "+f.name)
        check(result.stdout.splitlines()==(data/"verification.txt").read_text().splitlines(),
              "Printed diagnostics differ")
    print("Recomputed all CSV files and verified the nine manuscript table entries.")

if __name__=="__main__":
    manifest()
    totals()
    repeat()
