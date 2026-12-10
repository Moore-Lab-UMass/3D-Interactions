
yes=read.table("tmp.yes")
no=read.table("tmp.no")

cat(wilcox.test(yes$V3,no$V3)$p.value)
