import sys

d={"P-E":0, "P-C":0, "P-O":0}

i=2
for line in open(sys.argv[1]):
    line=line.rstrip().split("\t")
    key=line[i].rstrip()
    if key == "P-Ed" or key == "P-Ep":
        key = "P-E"
    elif key == "P-C":
        key = "P-C"
    else:
        key = "P-O"
    d[key] += 1

print(str(d["P-E"]) + "\t" + str(d["P-C"]) + "\t" + str(d["P-O"]))


