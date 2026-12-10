
library(clinfun)

d=read.table("tmp.gini", sep="\t")

jonckheere.test(d$V2,d$V3, alternative="increasing")$p.value
