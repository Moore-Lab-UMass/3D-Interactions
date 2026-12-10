import sys

data = open(sys.argv[1])
promoterDict = {}

for line in data:
    line = line.rstrip().split("\t")
    if line[3] not in promoterDict:
        promoterDict[line[3]] = [line[-2],int(line[-1])]

for entry in promoterDict:
    print(entry + "\t" + promoterDict[entry][0] + "\t" + str(promoterDict[entry][1]))
