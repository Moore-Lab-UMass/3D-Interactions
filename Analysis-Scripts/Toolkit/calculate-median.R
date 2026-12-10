

d=read.table("tmp.c")
cat(aggregate(d$V2, list(paste(d$V4,d$V5,d$V6)), FUN=median)$x)
