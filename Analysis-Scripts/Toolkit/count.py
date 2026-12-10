import sys

d={}
i=int(sys.argv[2])
for line in open(sys.argv[1]):
    line=line.rstrip().split("\t")
    key=line[i]
    if key not in d:
        d[key]=1
    else:
         d[key]+=1

for entry in d:
    print(entry, "\t", d[entry])
