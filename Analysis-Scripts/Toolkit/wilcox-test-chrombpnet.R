e=read.table("tmp.calc")

p=pairwise.wilcox.test(e$V2,e$V4)$p.value
cat(p)
