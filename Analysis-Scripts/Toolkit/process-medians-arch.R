
e=read.table("tmp.gini")



p=pairwise.wilcox.test(e$V2,e$V3)$p.value
cat(p)
