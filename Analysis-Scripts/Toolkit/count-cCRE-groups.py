import sys

groups = ["P-P", "P-E", "P-C", "P-O", "P-I", "P-N"]
d = {group: 0 for group in groups}

i=int(sys.argv[2])
for line in open(sys.argv[1]):
    line=line.rstrip().split("\t")
    key=line[i]
    if "P-E" in key:
        key="P-E"
    d[key]+=1

for entry in groups:
    print(entry, "\t", d[entry])
