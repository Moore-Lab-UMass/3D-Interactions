import pyBigWig, sys
import numpy as np
bw = pyBigWig.open(sys.argv[1])

threshold = 0.1

regions = open(sys.argv[2])
for line in regions:
    line = line.rstrip().split("\t")
    chrom = line[0]
    start = int(line[1])
    stop = int(line[2])
    vals = np.array(bw.values(chrom, start, stop, numpy=True))
    max_val = vals.max()
    n_high = int((vals >= threshold * max_val).sum()) if max_val > 0 else 0
    print("\t".join(line) + "\t" + str(n_high) + "\t" + str(max_val))

