
a=read.table("tmp.a")
b=read.table("tmp.b")

p=wilcox.test(a[,1], b[,1], paired=TRUE)$p.value
cat(p)
