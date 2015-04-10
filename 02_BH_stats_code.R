# This code calculates various quantitites and statistics from the growth, flux, and excess atom fraction results


#Week 1: calculate the number of taxa that grew, grew with priming, grew on glucose with priming:
  #Total number of taxa:
  N.taxa <- length(levels(factor(all.comparisons$taxonID)))
  N.taxa
  #Number of taxa that grew with no added glucose:
  inds <- all.comparisons$comparisonID == 1
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  
  #Number of taxa that grew with added glucose:
  inds <- all.comparisons$comparisonID == 2
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  
  #Number of taxa that grew on added glucose:
  inds <- all.comparisons$comparisonID == 3
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  


#Week 6: calculate the number of taxa that grew, grew with priming, grew on glucose with priming:
  #Total number of taxa:
  N.taxa <- length(levels(factor(all.comparisons$taxonID)))
  N.taxa
  #Number of taxa that grew with no added glucose:
  inds <- all.comparisons$comparisonID == 5
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  
  #Number of taxa that grew with added glucose:
  inds <- all.comparisons$comparisonID == 6
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  
  #Number of taxa that grew on added glucose:
  inds <- all.comparisons$comparisonID == 7
  sum(all.comparisons$r.boot.CI.L[inds] > 0, na.rm=TRUE)  




#Calculate the GC content for all taxa (using reference treatments from Week 1):
  taxa <- levels(factor(taxa.id$taxon))
  N.taxa <- length(levels(factor(taxa.id$taxon)))
  GC.taxa <- cbind(GC=numeric(dim(taxa.id)[1]), taxa.id)
  for (n in 1:N.taxa){
    Tref <- data.melted[data.melted$taxon==taxa[n] & (data.melted$trt.code=="1_C_16O" | data.melted$trt.code=="1_P_12Cplus16O"),]
    Tref.MW.out <- MW.calc(X=Tref, vars=c("density.g.ml", "copies", "tube"))
    GC.taxa$GC[n] <- Tref.MW.out$GC
  }


#Write the results (GC.taxa) to a text file:
  write.table(GC.taxa, "qSIP_output/BH_GC_taxa.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
