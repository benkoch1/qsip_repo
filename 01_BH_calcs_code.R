# This code imports the BH qSIP data sets and performs the basic calculations on the data


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/WAD.func.R")   #WAD.func
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/fit.norm.func.R")   #fit.norm.func
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.WAD.func.R")    #boot.WAD.func
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/diff.wad.calc.R")    #diff.wad.calc
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.diff.wad.R")   #boot.diff.wad
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/MW.calc.R")   #MW.calc
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/comparison.message.R")    #comparison.message
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/ape.calc.R")    #ape.calc
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.diff.ape.R")    #boot.diff.ape
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/r.calc.R")   #r.calc
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.diff.r.R")   #boot.diff.r
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.TUBE.func.R")    #boot.TUBE.func
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/f.calc.R")   #f.calc
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/boot.diff.f.R")   #boot.diff.f
  source("/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo/all.taxa.calcs.R")   #all.taxa.calcs


#Import raw data & taxomic information and format raw data for analysis:
  #Read in taxonomic information (currently represented as long column names in the raw data file)
    taxa.id <- read.table("qSIP_data/BH_taxa_id.txt", header=T, sep="\t", stringsAsFactors=T, na.strings="")
  #Add a unique identifier code for each taxon to the "taxa.id" data frame:
    taxa.id <- data.frame(taxon=seq(1, nrow(taxa.id)), taxa.id)
    
  #Read in raw data (skip first few lines, including header)
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/BH_Dual_SIP_IRMS_Data.txt", skip=1, header=F, sep="\t", stringsAsFactors=T)
  #Name columns; columns 6 and up are given a unique identifier code for taxon to match that in the "taxa.id" data frame
    names(data)[1:5] <- c("SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number")
    names(data)[6:ncol(data)] <- seq(1,ncol(data)-5)
    
  #Add a column for the sum of proportional abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,6:ncol(data)])

  #Do not correct the proportional abundances of all taxa by scaling by their sum 
  #(they don't sum to 1, but that is because proportional abundances of rare taxa are not given (removed at the bioinformatics stage) even though these rare taxa are included in the total 'copy.number'
    needs.correcting <- F
    if (needs.correcting) {
      data[6:(ncol(data)-1)] <- data[6:(ncol(data)-1)]/data$sum.abundance
    }

  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL
    ncopies <- data$copy.number*data[,6:(ncol(data)-1)]
    ncopies <- cbind(data[,1:5], ncopies)  # add first 5 columns of data to ncopies

  #Add tube ID to ncopies
    dotpos <- regexpr("\\.[^\\.]*$", ncopies$SampleID)	# find ".", (number prior to "." is tube number)
    tube <- substr(ncopies$SampleID, 1, dotpos-1)
    ncopies <- cbind(tube, ncopies)

  #Melt data into long format by tube, trt.code, DNA conc, density and copy number;
  #Do this for ncopies and for relative abundance. Merge these to into 1 masterfile: data.melted
    ncopies.melted <- melt(ncopies, variable.name="taxon", id=c("tube","SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number"), value.name="copies")
    rel.abundance.melted <- melt(data, variable.name="taxon", id=c("SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number"), value.name="rel.abundance")
    data.melted <- merge(ncopies.melted, rel.abundance.melted)

  #Merge taxa data and reorder data frame by taxon and SampleID
    data.melted <- merge(data.melted, taxa.id)
    data.melted <- data.melted[order(data.melted$taxon, data.melted$SampleID),]


#Import soil extraction data & calculate mass of soil in each tube:
  Sdat <- read.table("qSIP_data/BH_SoilExtractionData.txt", header=TRUE, sep="\t")
  Sdat$tube <- factor(Sdat$tube)
  Sdat$g.soil <- Sdat$ug.DNA.added.to.tube / Sdat$ug.DNA.g.soil
  summary(Sdat)


#Import data frame containing the treatment comparisons to perform:
  Tcompare <- read.table("qSIP_data/BH_TreatmentComparisons1.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","factor","factor","character","numeric","character"))
  summary(Tcompare)
  Tcompare


#Some examples of how to use the functions:
  #Create a subset of the data containing only data for taxon 104 in tube 2 of treatment '1_C_16O'
    T104T1T2 <- data.melted[data.melted$taxon==104 & data.melted$trt.code=="1_C_16O" & data.melted$tube=="2",]
  #Calculate the weighted average density for taxon 104 in tube 2:
    T104T1T2.wad.out <- WAD.func(y=T104T1T2$copies, x=T104T1T2$density.g.ml)
    T104T1T2.wad.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of treatment '1_C_16O'
    T104T1 <- data.melted[data.melted$taxon==104 & data.melted$trt.code=="1_C_16O",]
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '1_C_16O'
    T104T1.boot.out <- boot.WAD.func(X=T104T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T104T1.boot.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of treatment '1_C_18O'
    T104T2 <- data.melted[data.melted$taxon==104 & data.melted$trt.code=="1_C_18O",]
  #Calculate the difference in weighted average density (with bootstrapped estimates of uncertainty) between the '1_C_18O' and '1_C_16O' treatments for taxon 104
    T104T1v2.out <- boot.diff.wad(T104T1, T104T2, vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000, tailed.test=1)
    T104T1v2.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of the 'reference' treatments (i.e., '1_C_16O' & '1_P_12Cplus16O')
    T104ref <- data.melted[data.melted$taxon==104 & (data.melted$trt.code=="1_C_16O" | data.melted$trt.code=="1_P_12Cplus16O"),]
  #Calculate the molecular weight, GC content, and average number of carbon and oxygen atoms per DNA nucleotide for taxon 104:
    T104ref.MW.out <- MW.calc(X=T104ref, vars=c("density.g.ml", "copies", "tube"))
    T104ref.MW.out
  #Calculate the excess atom fraction of 18O (with bootstrapped estimates of uncertainty) in the '1_C_18O' vs. the '1_C_16O' treatment for taxon 104
    T104T1v2.ape.out <- boot.diff.ape(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, iso.compare="18O", vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000)
    T104T1v2.ape.out
  #Calculate the intrinsic rate of increase (r, with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.r.out <- boot.diff.r(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, iso.compare="18O", days=7, vars=c("density.g.ml", "copies", "tube", "trt.code"), prop.O.from.water=0.50, CI=0.90, draws=1000)
    T104T1v2.r.out
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '1_C_16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T104T1.tube.out <- boot.TUBE.func(X=T104T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T104T1.tube.out
  #Calculate the flux of carbon into biomass (with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.f.out <- boot.diff.f(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=7, vars=c("density.g.ml", "copies", "tube", "trt.code", "g.soil"), prop.O.from.water=0.50, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T104T1v2.f.out
  #Note that the 'message' in the output of most of the functions warns if a taxon was not detected in a tube(s) (as was the case for taxon 74):
    T74T1 <- data.melted[data.melted$taxon==74 & data.melted$trt.code=="1_C_16O",]
    T74T1.boot.out <- boot.WAD.func(X=T74T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T74T1.boot.out
    T74T2 <- data.melted[data.melted$taxon==74 & data.melted$trt.code=="1_C_18O",]
    T74T1v2.out <- boot.diff.wad(T74T1, T74T2, vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000, tailed.test=1)
    T74T1v2.out


#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: the reference treatments for the comparisons are restricted to those in the same week of the experiment
  #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       set prop.O.from.water=0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "trt.code", "g.soil"), prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
  summary(all.comparisons)
  dim(all.comparisons)

#Compare 18O growth results to the case where prop.O.from.water=0.50:
  all.comparisons.5 <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "trt.code", "g.soil"), prop.O.from.water=0.50, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1)
  
  all.comparisons.3 <- all.comparisons
  #Get only the 18O comparisons:
  comparisons.18O.3 <- all.comparisons.3[all.comparisons.3$comparisonID %in% c(1,2,5,6),]
  comparisons.18O.5 <- all.comparisons.5[all.comparisons.5$comparisonID %in% c(1,2,5,6),]

  min(c(comparisons.18O.3$r.boot.median, comparisons.18O.5$r.boot.median), na.rm=TRUE)
  max(c(comparisons.18O.3$r.boot.median, comparisons.18O.5$r.boot.median), na.rm=TRUE)
  min(c(comparisons.18O.3$r.boot.CI.L, comparisons.18O.5$r.boot.CI.L), na.rm=TRUE)
  max(c(comparisons.18O.3$r.boot.CI.U, comparisons.18O.5$r.boot.CI.U), na.rm=TRUE)
  par(mai=c(1.02, 1.02, 0.82, 0.42))
  plot(x=comparisons.18O.5$r.boot.median, y=comparisons.18O.3$r.boot.median, bty="l", type="p", pch=21, bg="black", xlim=c(-0.02, 0.34), ylim=c(-0.02, 0.34), xlab=expression(paste("r (day"^-1, ") using 0.50", sep="")), ylab=expression(paste("r (day"^-1, ") using 0.33", sep="")), main="18O growth rates (median of bootstrap estimates)")
  # plot(x=comparisons.18O.5$r.boot.median, y=comparisons.18O.3$r.boot.median, bty="l", type="p", pch=21, bg="black", xlim=c(-0.08, 1.1), ylim=c(-0.08, 1.1), xlab=expression(paste("r (day"^-1, ") using 0.50", sep="")), ylab=expression(paste("r (day"^-1, ") using 0.33", sep="")), main="18O growth rates (median & CI of bootstrap estimates)")
  # arrows(x0=comparisons.18O.5$r.boot.CI.L, y0=comparisons.18O.3$r.boot.median, x1=comparisons.18O.5$r.boot.CI.U, y1=comparisons.18O.3$r.boot.median, length=0, angle=90, code=3, col="black")
  # arrows(x0=comparisons.18O.5$r.boot.median, y0=comparisons.18O.3$r.boot.CI.L, x1=comparisons.18O.5$r.boot.median, y1=comparisons.18O.3$r.boot.CI.U, length=0, angle=90, code=3, col="black")
  abline(a=0, b=1, col="red")


#Write the results (all.comparisons) to a text file:
  write.table(all.comparisons, "qSIP_output/all_comparisons.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
