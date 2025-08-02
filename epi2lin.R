require(igraph)
require(stringi)
require(pbapply)
require(seqinr)
require(stringr)

m=read.csv("distances.csv")
rownames(m)=m[,1]
m=m[,-1]
mam=m
mam[mam>12]=0
g=graph_from_adjacency_matrix(as.matrix(mam), mode = "undirected", weighted = T)
plot(g)

ee=ends(g, E(g))
eew=data.frame(ee,w=edge_attr(g)$weight)
eelong=ee[eew$w>6.5,]
nee=apply(eelong,1,\(l) {
  n1=stri_extract_all_regex(l[[1]], "\\d+")[[1]]
  n2=stri_extract_all_regex(l[[2]], "\\d+")[[1]]
  (rbind(c(l[1],paste(n1,"dummy",n2, sep="_")),
        c(paste(n1,"dummy",n2, sep="_"),l[2])))
})
nee=array(nee, dim=c(2,length(nee)/2))
ee=ee[(eew$w<=6.5),]
ee=rbind(ee,nee)
g=graph_from_edgelist(ee, directed = F)
d=distances(g)
realv=V(g)[!grepl("dumm",names(V(g)))]
p=all_simple_paths(g,realv,realv)
p=p[lengths(p)>6]                   
p=lapply(p, names)
dp=pbsapply(p,\(s) sum(grepl("dumm",s))/length(s))
p0=p[dp==0]
p01=sapply(p0,\(l){
  paste(a(str_to_title(unlist(stri_extract_all_regex(l, "([A-Z])\\w+")))), collapse="")
})
p01_9=p01[nchar(p01)==9]
save(g,p,p01,p01_9, file="epi2lin.RData")
