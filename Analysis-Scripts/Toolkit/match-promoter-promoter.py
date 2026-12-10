import sys


def Create_PLS_Gene_Dict(plsGenes):
    plsGeneDict = {}
    for line in plsGenes:
        line = line.rstrip().split("\t")
        line[0] = line[0].rstrip()
        if line[0] not in plsGeneDict:
            plsGeneDict[line[0]] = [line[1]]
        else:
            plsGeneDict[line[0]].append(line[1])
    return plsGeneDict



def Create_PLS_Link_Dict(plsLinks):
    plsLinkDict = {}
    for line in plsLinks:
        line = line.rstrip().split("\t")
        if line[3] not in plsLinkDict:
            plsLinkDict[line[3]] = {line[1]:[]}
        elif line[1] not in plsLinkDict[line[3]]:
            plsLinkDict[line[3]][line[1]] = []
        plsLinkDict[line[3]][line[1]].append(line[7])
    return plsLinkDict


plsGenes = open(sys.argv[1])
plsGeneDict = Create_PLS_Gene_Dict(plsGenes)
plsGenes.close()

plsLinks = open(sys.argv[2])
plsLinkDict = Create_PLS_Link_Dict(plsLinks)
plsLinks.close()

for entry in plsLinkDict:
    keys = list(plsLinkDict[entry])
    for pls1 in plsLinkDict[entry][keys[0]]:
        for pls2 in plsLinkDict[entry][keys[1]]:
            for gene1 in plsGeneDict[pls1]:
                for gene2 in plsGeneDict[pls2]:
                    print(pls1 + "\t" + pls2 + "\t" + entry + "\t" + gene1 + "\t" + gene2)
