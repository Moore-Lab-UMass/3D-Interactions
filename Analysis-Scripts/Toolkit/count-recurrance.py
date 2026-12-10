import sys

d=[0,0,0,0,0,0]

for line in open(sys.argv[1]):
    line = line.rstrip().split("\t")
    col = int(line[-1])-1
    d[col] += 1

x=[str(i) for i in d]
print("\t".join(x))

