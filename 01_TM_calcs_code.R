# This code imports the TM qSIP data sets and performs the basic calculations on the data


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("qSIP_repo/WAD.func.R")   #WAD.func
  source("qSIP_repo/fit.norm.func.R")   #fit.norm.func
  source("qSIP_repo/boot.WAD.func.R")    #boot.WAD.func
  source("qSIP_repo/diff.wad.calc.R")    #diff.wad.calc
  source("qSIP_repo/boot.diff.wad.R")   #boot.diff.wad
  source("qSIP_repo/MW.calc.R")   #MW.calc
  source("qSIP_repo/MW.calc.Schildkraut.R")   #MW.calc.Schildkraut
  source("qSIP_repo/comparison.message.R")    #comparison.message
  source("qSIP_repo/ape.calc.R")    #ape.calc
  source("qSIP_repo/boot.diff.ape.R")    #boot.diff.ape
  source("qSIP_repo/r.calc.R")   #r.calc
  source("qSIP_repo/boot.diff.r.R")   #boot.diff.r
  source("qSIP_repo/boot.TUBE.func.R")    #boot.TUBE.func
  source("qSIP_repo/f.calc.R")   #f.calc
  source("qSIP_repo/boot.diff.f.R")   #boot.diff.f
  source("qSIP_repo/all.taxa.calcs.R")   #all.taxa.calcs
  source("qSIP_repo/boot.pop.R")    #boot.pop
  source("qSIP_repo/boot.TUBE.pop.R")   #boot.TUBE.pop
  source("qSIP_repo/comparison.message.pop.R")    #comparison.message.pop
  source("qSIP_repo/r.calc.pop.R")    #r.calc.pop
  source("qSIP_repo/f.calc.pop.R")    #f.calc.pop
  source("qSIP_repo/boot.r.pop.R")    #boot.r.pop
  source("qSIP_repo/boot.f.pop.R")    #boot.f.pop
  source("qSIP_repo/all.taxa.calcs.pop.R")    #all.taxa.calcs.pop


#Import raw data & save taxon names to create a dataframe of taxonomic codes and data:
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/TM_qSIP_data.txt", header=T, sep="\t", stringsAsFactors=T)
    taxa.names <- taxa.names.raw <- names(data)[12:ncol(data)]
  #Rename taxa columns; columns 12 and up are given a unique identifier code for taxon to match that in the to-be-created "taxa.id" data frame
    names(data)[12:ncol(data)] <- seq(1,ncol(data)-11)
    
  #Add a column for the sum of proportional abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,12:ncol(data)])

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all taxa are included and they already sum to 1
    data$sum.abundance

  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL
    ncopies <- data$qPCR.16S.copies.ul*data[,12:(ncol(data)-1)]
    ncopies <- cbind(data[,1:11], ncopies)  # add first 11 columns of data to ncopies

  #Create tube IDs and add fraction numbers to ncopies
    tube.key <- gsub(pattern="(.*)(\\d)\\-(.+)", replacement="\\2\\.\\1", x=ncopies$sample, perl=TRUE)
    tube <- as.numeric(factor(tube.key))
    fraction <- gsub(pattern="(.*)(\\d)\\-(.+)", replacement="\\3", x=ncopies$sample, perl=TRUE)
    ncopies <- cbind(tube, fraction, ncopies)
    ncopies$fraction <- as.numeric(as.character(ncopies$fraction))

  #Melt data into long format by rep, tmt, density , DNA.ng.ul, etc.;
  #Do this for ncopies and for relative abundance, then merge these to into 1 masterfile: data.melted
    ncopies.melted <- melt(data=ncopies, id.vars=c("tube", "fraction", "rep", "tmt", "sample", "nD", "density.g.ml", "DNA.ng.ul", "DNA.percent.tube", "qPCR.16S.copies.ul", "qPCR.DNA.ng.ul", "ng.DNA.g.soil.calc", "copies.g.soil.calc"), measure.vars=as.character(1:364), variable.name="taxon", value.name="copies")
    rel.abundance.melted <- melt(data=data, id.vars=c("rep", "tmt", "sample", "nD", "density.g.ml", "DNA.ng.ul", "DNA.percent.tube", "qPCR.16S.copies.ul", "qPCR.DNA.ng.ul", "ng.DNA.g.soil.calc", "copies.g.soil.calc"), measure.vars=as.character(1:364), variable.name="taxon", value.name="rel.abundance")
    data.melted <- merge(ncopies.melted, rel.abundance.melted)

  #Create a dataframe of taxonomic codes and data:
    taxa.id <- data.frame(matrix(NA, nrow=length(taxa.names), ncol=7))
    names(taxa.id)<- c("taxon", "kingdom", "phylum", "class", "order", "family", "genus")
    for (i in 1:length(taxa.names)){      #separate taxonomic assignments based on the ".w__" separators
      taxa.names[i] <- gsub(pattern="(.*)\\.\\.(.*)", replacement="\\1\\.\\2", x=taxa.names[i], perl=TRUE)              #replace any ".." with "."
      taxa.names[i] <- gsub(pattern="(.*)\\.\\.(.*)", replacement="\\1\\.\\2", x=taxa.names[i], perl=TRUE)              #replace any ".." with "."
      taxa.names[i] <- gsub(pattern="(.*)\\.\\.(.*)", replacement="\\1\\.\\2", x=taxa.names[i], perl=TRUE)              #replace any ".." with "."
      taxa.names[i] <- gsub(pattern="(.*)\\.\\.(.*)", replacement="\\1\\.\\2", x=taxa.names[i], perl=TRUE)              #replace any ".." with "."
      taxa.names[i] <- gsub(pattern="(.*)\\.\\.(.*)", replacement="\\1\\.\\2", x=taxa.names[i], perl=TRUE)              #replace any ".." with "."
      taxa.id$taxon[i] <- i
      taxa.id$kingdom[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\1", x=taxa.names[i], perl=TRUE)
      taxa.id$phylum[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\2", x=taxa.names[i], perl=TRUE)
      taxa.id$class[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\3", x=taxa.names[i], perl=TRUE)
      taxa.id$order[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\4", x=taxa.names[i], perl=TRUE)
      taxa.id$family[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\5", x=taxa.names[i], perl=TRUE)
      taxa.id$genus[i] <- gsub(pattern="k[\\_]+([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*([^\\_]*)\\.+\\w+\\_+\\.*(.*)", replacement="\\6", x=taxa.names[i], perl=TRUE)
    }
    for (i in 1:dim(taxa.id)[1]){       #deal with oddly-separated "Other" taxonomic assignments
      for (j in 2:dim(taxa.id)[2]){
        if (!is.null(taxa.id[i,j]) & grepl(pattern="Other", x=taxa.id[i,j], perl=TRUE)){
          taxa.names[i] <- gsub(pattern="(.*)\\_\\_\\.(.*)", replacement="\\1\\_\\_\\2", x=taxa.names[i], perl=TRUE)              #replace any "__." with "__"
          taxa.names[i] <- gsub(pattern="(.*)\\_\\_\\.(.*)", replacement="\\1\\_\\_\\2", x=taxa.names[i], perl=TRUE)              #replace any "__." with "__"
          taxa.names[i] <- gsub(pattern="(.*)\\_\\_\\.(.*)", replacement="\\1\\_\\_\\2", x=taxa.names[i], perl=TRUE)              #replace any "__." with "__"
          taxa.names[i] <- gsub(pattern="(.*)\\_\\_\\.(.*)", replacement="\\1\\_\\_\\2", x=taxa.names[i], perl=TRUE)              #replace any "__." with "__"
          taxa.names[i] <- gsub(pattern="(.*)\\_\\_\\.(.*)", replacement="\\1\\_\\_\\2", x=taxa.names[i], perl=TRUE)              #replace any "__." with "__"
          if (j==2) taxa.id$kingdom[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\1", x=taxa.names[i], perl=TRUE)
          if (j==3) taxa.id$phylum[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\2", x=taxa.names[i], perl=TRUE)
          if (j==4) taxa.id$class[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\3", x=taxa.names[i], perl=TRUE)
          if (j==5) taxa.id$order[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\4", x=taxa.names[i], perl=TRUE)
          if (j==6) taxa.id$family[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\5", x=taxa.names[i], perl=TRUE)
          if (j==7) taxa.id$genus[i] <- gsub(pattern="k[\\_]+([^\\_\\.]*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)\\.+(.*)", replacement="\\6", x=taxa.names[i], perl=TRUE)
        }
      }
    }
    for (i in 1:dim(taxa.id)[1]){       #remove the "w__" prefixes off of some of the assignments left over from the step above
      for (j in 2:dim(taxa.id)[2]){
        if (!is.null(taxa.id[i,j]) & grepl(pattern="\\w\\_+", x=taxa.id[i,j], perl=TRUE)){
          taxa.id[i,j] <- gsub(pattern="\\w\\_+(.*)", replacement="\\1", x=taxa.id[i,j], perl=TRUE)
        }
      }
    }
    #Convert '' to NA:
    for (i in 1:dim(taxa.id)[1]){
      for (j in 2:dim(taxa.id)[2]){
        if (taxa.id[i,j] == ""){
          taxa.id[i,j] <- NA
        }
      }
    }
    #Convert character vectors to factors:
    for (j in 2:dim(taxa.id)[2]){
      taxa.id[,j] <- factor(taxa.id[,j])
    }
    taxa.id

  #Merge taxa data and reorder data frame by taxon, tube (rep & treatment), and fraction:
    data.melted <- merge(data.melted, taxa.id)
    data.melted <- data.melted[order(data.melted$taxon, data.melted$tube, data.melted$fraction),]
    rownames(data.melted) <- 1:dim(data.melted)[1]
    
  #Remove observations (fractions) where 16S copies were not measured:
    #First collect those fractions where 16S copies were not measured to assess the proportion of total DNA represented in those fractions
    data.melted.no.16S <- data.melted[is.na(data.melted$copies),]
    data.melted <- data.melted[!is.na(data.melted$copies),]
    #Proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data:
    #(so long as these proportions are low, there shouldn't be a problem estimating total 16S copies per tube based on the sum of fractions with 16S copies)
    prop.DNA.missing <- tapply(data.melted.no.16S$DNA.percent.tube, INDEX=list(data.melted.no.16S$tube, data.melted.no.16S$taxon), sum)
    prop.DNA.missing <- rbind(prop.DNA.missing[1:13,], rep(0, dim(prop.DNA.missing)[2]), prop.DNA.missing[14,])
    rownames(prop.DNA.missing)[14:15] <- c("14", "15")
    #Look at the proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data
    #remember, there is no taxon-level variation (because DNA is quantified in bulk); therefore look at the values per tube across all taxa:
    apply(prop.DNA.missing, 1, max)
    #For all tubes except 9 & 15 (18O-rep3 & 18O-rep5), there is less than 3% of total DNA in fractions that lack 16S data, indicating that for these tubes, the sum of 16S copies across all fractions should adequately represent tube-level 16S abundances
    #Tube 9 (18O-rep3) has 10% of total DNA in missing 16D fractions
    #Tube 15 (18O-rep5) has 24% of total DNA in missing 16D fractions



#BASED ON THE ABOVE ANALYSIS, DROP TUBES 9 AND 15 (18O-REP3 & 18O-REP5) FROM FURTHER ANALYSIS:
  data.melted <- data.melted[!is.element(data.melted$tube, c(9,15)),]
  #(reorder data frame by taxon, tube (rep & treatment), and fraction)
  data.melted <- data.melted[order(data.melted$taxon, data.melted$tube, data.melted$fraction),]
  rownames(data.melted) <- 1:dim(data.melted)[1]



#Isolate soil extraction data & calculate mass of soil in each tube:
  Sdat <- read.table("qSIP_data/TM_SoilExtractionData.txt", header=TRUE, sep="\t")
  #Assign tube numbers in same way as was done above for full data set:
  tube.key <- gsub(pattern="(.*)\\-(\\d+)", replacement="\\2\\.\\1", x=Sdat$sample, perl=TRUE)
  Sdat$tube <- as.numeric(factor(tube.key))
  Sdat$g.soil.check <- Sdat$total.ng.DNA / Sdat$ng.DNA.g.soil
  Sdat$g.soil - Sdat$g.soil.check
  summary(Sdat)
  Sdat


#Import Time0 data & save taxon names to check that they are the same as in the full dataset:
  #NOTE: treatment code names cannot contain spaces
    data.T0 <- read.table("qSIP_data/TM_qSIP_T0_Data.txt", header=T, sep="\t", stringsAsFactors=T)
    taxa.names.T0 <- names(data.T0)[6:ncol(data.T0)]
  #Check that taxa names in T0 dataset are the same as those in the full (raw) dataset:
    taxa.names.raw == taxa.names.T0
    sum(taxa.names.raw != taxa.names.T0)
  #They are the same.
  #Rename taxa columns as was done for full dataset; columns 6 and up are given a unique identifier code for taxon to match that in the "taxa.id" data frame
    names(data.T0)[6:ncol(data.T0)] <- seq(1,ncol(data.T0)-5)

  #Add a column for the sum of proportional abundance of all taxa by fraction
    data.T0$sum.abundance <- apply(data.T0[,6:dim(data.T0)[2]], 1, sum)

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all taxa are included and they already sum to 1
    data.T0$sum.abundance
    
  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL
    ncopies.T0 <- data.T0$qPCR.16S.copies.ul*data.T0[,6:(ncol(data.T0)-1)]
    ncopies.T0 <- cbind(data.T0[,1:5], ncopies.T0)  # add first 5 columns of data to ncopies

  #Create tube IDs
    tube.T0 <- numeric(dim(ncopies.T0)[1])
    for (j in 1:dim(ncopies.T0)[1]){
      tube.T0[j] <- unique(ncopies$tube[ncopies$rep == ncopies.T0$rep[j] & as.character(ncopies$tmt) == as.character(ncopies.T0$tmt[j])])
    }
    ncopies.T0 <- cbind(tube=tube.T0, ncopies.T0)


#Create a tube-level 16S dataset by adding analagous tube-level data to Time0 data set (assume tube = sum of fractions; see the check on this assumption above):
  #Create an empty data frame:
    ncopies.tube <- data.frame(matrix(NA, nrow=length(levels(factor(ncopies$rep))) * length(levels(ncopies$tmt)), ncol=dim(ncopies.T0)[2]))
    names(ncopies.tube) <- names(ncopies.T0)
    ncopies.tube[,] <- NA

  #Calculate number of copies per uL:
    for (k in unique(ncopies$tube)){
      if (unique(ncopies$tmt[ncopies$tube == k]) == "Time0"){
        ncopies.tube[k,] <- ncopies.T0[ncopies.T0$tube == k,]
        ncopies.tube$tmt[k] <- as.character(ncopies.T0$tmt[ncopies.T0$tube == k])
      }
      else {
        ncopies.tube$tube[k] <- k
        ncopies.tube$rep[k] <- unique(ncopies$rep[ncopies$tube == k])
        ncopies.tube$tmt[k] <- as.character(unique(ncopies$tmt[ncopies$tube == k]))
        ncopies.tube$sample[k] <- unique(ncopies$rep[ncopies$tube == k])
        ncopies.tube[k,7:dim(ncopies.tube)[2]] <- apply(ncopies[ncopies$tube == k, 14:dim(ncopies)[2]], 2, sum, na.rm=TRUE)
        ncopies.tube$qPCR.16S.copies.ul[k] <- sum(ncopies.tube[k,7:dim(ncopies.tube)[2]])
        ncopies.tube$DNA.ng.ul[k] <- Sdat$mean.qubit.ng.ul[Sdat$tube == k]
      }
    }
    ncopies.tube$tmt <- factor(ncopies.tube$tmt)
    ncopies.tube[,1:10]
    
  #Check that the sum of copies/uL across all taxa is the same as the tube-level estimate of total copies/uL:
    data.frame(ncopies.tube$qPCR.16S.copies.ul, apply(ncopies.tube[,7:dim(ncopies.tube)[2]], 1, sum))

  #Melt tube-level 16S data into long format by tube, rep, tmt, density, etc.;
    ncopies.tube.melted <- melt(data=ncopies.tube, id.vars=c("tube", "rep", "tmt", "sample"), measure.vars=as.character(1:364), variable.name="taxon", value.name="copies")

  #Merge with taxa data and reorder data frame by taxon and tube (rep & treatment):
    ncopies.tube.melted <- merge(ncopies.tube.melted, taxa.id)
    ncopies.tube.melted <- ncopies.tube.melted[order(ncopies.tube.melted$taxon, ncopies.tube.melted$tube),]
    rownames(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]



#BASED ON THE ABOVE ANALYSIS, DROP TUBES 9 AND 15 (18O-REP3 & 18O-REP5) FROM FURTHER POPULATION-LEVEL ANALYSIS:
  ncopies.tube.melted <- ncopies.tube.melted[!is.element(ncopies.tube.melted$tube, c(9,15)),]
  #(reorder data frame by taxon and tube (rep & treatment))
  ncopies.tube.melted <- ncopies.tube.melted[order(ncopies.tube.melted$taxon, ncopies.tube.melted$tube),]
  rownames(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]



#Import data frame containing the treatment comparisons to perform:
  Tcompare <- read.table("qSIP_data/TM_TreatmentComparisons.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","factor","factor","character","numeric","character"))
  summary(Tcompare)
  Tcompare


#Import data frame containing the Time 0 treatment comparisons to perform:
  TcompareTime0 <- read.table("qSIP_data/TM_TreatmentComparisons_Time0.txt", header=TRUE, sep="\t", colClasses=c("factor","character","character","numeric","character"))
  summary(TcompareTime0)
  TcompareTime0


#Some examples of how to use the functions:
  #Create a subset of the data containing only data for taxon 104 in tube 2 of treatment '16O'
    T104T1T2 <- data.melted[data.melted$taxon==104 & data.melted$tmt=="16O" & data.melted$tube==2,]
  #Calculate the weighted average density for taxon 104 in tube 2:
    T104T1T2.wad.out <- WAD.func(y=T104T1T2$copies, x=T104T1T2$density.g.ml)
    T104T1T2.wad.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of treatment '16O'
    T104T1 <- data.melted[data.melted$taxon==104 & data.melted$tmt=="16O",]
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '16O'
    T104T1.boot.out <- boot.WAD.func(X=T104T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T104T1.boot.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of treatment '18O'
    T104T2 <- data.melted[data.melted$taxon==104 & data.melted$tmt=="18O",]
  #Calculate the difference in weighted average density (with bootstrapped estimates of uncertainty) between the '18O' and '16O' treatments for taxon 104
    T104T1v2.out <- boot.diff.wad(T104T1, T104T2, vars=c("density.g.ml", "copies", "tube", "tmt"), CI=0.90, draws=1000, tailed.test=1)
    T104T1v2.out
  #Create a subset of the data containing only data for taxon 104 in all tubes of the 'reference' treatments (i.e., '16O')
    T104ref <- data.melted[data.melted$taxon==104 & (data.melted$tmt=="16O"),]
  #Calculate the molecular weight, GC content, and average number of carbon and oxygen atoms per DNA nucleotide for taxon 104:
    T104ref.MW.out <- MW.calc(X=T104ref, vars=c("density.g.ml", "copies", "tube"))
    T104ref.MW.out
  #Calculate the excess atom fraction of 18O (with bootstrapped estimates of uncertainty) in the '18O' vs. the '16O' treatment for taxon 104
    T104T1v2.ape.out <- boot.diff.ape(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, iso.compare="18O", vars=c("density.g.ml", "copies", "tube", "tmt"), CI=0.90, draws=1000)
    T104T1v2.ape.out
  #Calculate the intrinsic rate of increase (r, with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.r.out <- boot.diff.r(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, CI=0.90, draws=1000)
    T104T1v2.r.out
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T104T1.tube.out <- boot.TUBE.func(X=T104T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T104T1.tube.out
  #Calculate the flux of carbon into biomass (with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.f.out <- boot.diff.f(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T104T1v2.f.out
  #Note that the 'message' in the output of most of the functions warns if a taxon was not detected in a tube(s) (as was the case for taxon 303):
    T303T1 <- data.melted[data.melted$taxon==303 & data.melted$tmt=="16O",]
    T303T1.boot.out <- boot.WAD.func(X=T303T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T303T1.boot.out
    T303T2 <- data.melted[data.melted$taxon==303 & data.melted$tmt=="18O",]
    T303T2.boot.out <- boot.WAD.func(X=T303T2, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T303T2.boot.out
    T303T1v2.out <- boot.diff.wad(T303T1, T303T2, vars=c("density.g.ml", "copies", "tube", "tmt"), CI=0.90, draws=1000, tailed.test=1)
    T303T1v2.out


#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       set prop.O.from.water=0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
#####For now, rune with U=29.6=32.7*90.5:
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=(0.327*0.905), v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
  bootstrapped.filenames <- paste("qSIP_output/", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt", "bootstrapped_r.txt", "bootstrapped_C_fluxes.txt"), sep="")
  new.bootstrapped.filenames <- paste("qSIP_output/", "TM_", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt", "bootstrapped_r.txt", "bootstrapped_C_fluxes.txt"), sep="")
  file.rename(from=bootstrapped.filenames, to=new.bootstrapped.filenames)
  summary(all.comparisons)
  dim(all.comparisons)


#Write the results (all.comparisons) to a text file:
  dir.create(path=paste(getwd(), "/qSIP_output", sep=""), showWarnings=FALSE)
  write.table(all.comparisons, "qSIP_output/TM_all_comparisons.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Write the taxa.id dataframe to a text file:
  write.table(taxa.id, "qSIP_output/TM_taxa_ID.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)




#Some examples of how to use the population-level functions:
  #Create a subset of the data containing only data for taxon 74 in all tubes of treatment 'Time0'
    T74T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="Time0",]
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment 'Time0'
    T74T0.tube.copies.out <- boot.pop(X=T74T0.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
    T74T0.tube.copies.out
  #Create a subset of the data containing only data for taxon 74 in all tubes of treatment '16O'
    T74T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="16O",]
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment '16O'
    T74T1.tube.copies.out <- boot.pop(X=T74T1.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
    T74T1.tube.copies.out
  #Create a subset of the data containing only data for taxon 74 in all tubes of treatment '18O'
    T74T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="18O",]
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment '18O'
    T74T2.tube.copies.out <- boot.pop(X=T74T2.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
    T74T2.tube.copies.out
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatments '16O' and '18O' (both treatments at day 10 combined)
    T74T12.tube.copies.out <- boot.pop(X=rbind(T74T1.tube, T74T2.tube), vars=c("copies", "tube"), CI=0.90, draws=1000)
    T74T12.tube.copies.out
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment 'Time0' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T74T0.tube.copies.out <- boot.TUBE.pop(X=T74T0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=100, CI=0.90, draws=1000)
    T74T0.tube.copies.out
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment '16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T74T1.tube.copies.out <- boot.TUBE.pop(X=T74T1.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
    T74T1.tube.copies.out
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatment '18O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T74T2.tube.copies.out <- boot.TUBE.pop(X=T74T2.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
    T74T2.tube.copies.out
  #Calculate the bootstrapped (and observed) copies/uL for taxon 74 in treatments '16O' & '18O' (both treatments at day 10 combined) along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T74T12.tube.copies.out <- boot.TUBE.pop(X=rbind(T74T1.tube, T74T2.tube), M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
    T74T12.tube.copies.out
  #Calculate the rate of population increase (r, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using a linear growth model for 'Time0' and '16O' treatments only)
    T74T0v1.r.out.lin <- boot.r.pop(T0=T74T0.tube, Tt=T74T1.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="linear", vol=c(100, 50), CI=0.90, draws=1000)
    T74T0v1.r.out.lin
  #Calculate the rate of population increase (r, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' and '16O' treatments only)
    T74T0v1.r.out <- boot.r.pop(T0=T74T0.tube, Tt=T74T1.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
    T74T0v1.r.out
  #Calculate the rate of population increase (r, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' and '18O' treatments only)
    T74T0v2.r.out <- boot.r.pop(T0=T74T0.tube, Tt=T74T2.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
    T74T0v2.r.out
  #Calculate the rate of population increase (r, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' to '16O' & '18O' treatments combined at day 10)
    T74T0v12.r.out <- boot.r.pop(T0=T74T0.tube, Tt=rbind(T74T1.tube, T74T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
    T74T0v12.r.out
  #Calculate the flux of carbon into biomass (f, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' and '16O' treatments only)
    T74T0v1.f.out <- boot.f.pop(T0=T74T0.tube, Tt=T74T1.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T74T0v1.f.out
  #Calculate the flux of carbon into biomass (f, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' and '18O' treatments only)
    T74T0v2.f.out <- boot.f.pop(T0=T74T0.tube, Tt=T74T2.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T74T0v2.f.out
  #Calculate the flux of carbon into biomass (f, with bootstrapped estimates of uncertainty) for taxon 74 as determined by the change in the number of 16S copies over time (using an exponential growth model for 'Time0' to '16O' & '18O' treatments combined at day 10)
    T74T0v12.f.out <- boot.f.pop(T0=T74T0.tube, Tt=rbind(T74T1.tube, T74T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T74T0v12.f.out


#Run all population-based r & flux calculations for all taxa:
  #NOTES: the treatments for time t (day 10) abundances are both the 16O and 18O treatments ('Time0' is the only treatment used for time 0)
  #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons.pop <- all.taxa.calcs.pop(X.all=ncopies.tube.melted, comparisons=TcompareTime0, M.soil=Sdat, vars=c("taxon", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000))
  bootstrapped.filenames <- paste("qSIP_output/", c("bootstrapped_r_pop.txt", "bootstrapped_C_fluxes_pop.txt"), sep="")
  new.bootstrapped.filenames <- paste("qSIP_output/", "TM_", c("bootstrapped_r_pop.txt", "bootstrapped_C_fluxes_pop.txt"), sep="")
  file.rename(from=bootstrapped.filenames, to=new.bootstrapped.filenames)
  summary(all.comparisons.pop)
  dim(all.comparisons.pop)


#Write the results (all.comparisons.pop) to a text file:
  dir.create(path=paste(getwd(), "/qSIP_output", sep=""), showWarnings=FALSE)
  write.table(all.comparisons.pop, "qSIP_output/TM_all_comparisons_pop.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)




#Calculate birth, death, and net growth and flux rates:
  #{
    #Read in the bootstrapped growth and C fluxe estimates from the all.taxa.calcs & all.taxa.calcs.pop output:
      r.gross.boots <- read.table("qSIP_output/TM_bootstrapped_r.txt", header=TRUE, sep="")
      f.gross.boots <- read.table("qSIP_output/TM_bootstrapped_C_fluxes.txt", header=TRUE, sep="")
      r.net.boots <- read.table("qSIP_output/TM_bootstrapped_r_pop.txt", header=TRUE, sep="")
      f.net.boots <- read.table("qSIP_output/TM_bootstrapped_C_fluxes_pop.txt", header=TRUE, sep="")
      dim(r.gross.boots)
      dim(f.gross.boots)
      dim(r.net.boots)
      dim(f.net.boots)

    #First calculate the desired quantities for r (growth rate):
      #Get indices for the comparisons (there is only one for this dataset)
      inds1 <- r.gross.boots$comparisonID == 1            #growth with added water

    #Create a data frame to store results:
      all.rates <- data.frame(taxonID=factor(r.gross.boots$taxonID[inds1]))

    #Ensure that taxa are in the same order in the different bootstrapped results:
      sum(r.gross.boots$taxonID[inds1] != all.comparisons$taxonID[inds1])
      sum(all.comparisons$taxonID[inds1] != all.comparisons.pop$taxonID[inds1])
      sum(r.gross.boots$taxonID[inds1] != r.net.boots$taxonID[inds1])
      sum(f.gross.boots$taxonID[inds1] != f.net.boots$taxonID[inds1])
      sum(r.gross.boots$taxonID[inds1] != f.net.boots$taxonID[inds1])

    #Set desired CI:
      CI <- 0.90

    #Observed net growth rate (birth + death):
      all.rates$r.net.obs <- all.comparisons.pop$net.r.obs[inds1]

    #Observed gross growth rate (birth rate):
      all.rates$b.obs <- all.comparisons$r.obs[inds1]

    #Observed death rate (turnover):
      all.rates$d.obs <- all.comparisons.pop$net.r.obs[inds1] - all.comparisons$r.obs[inds1]

    #Net growth rate (birth + death):
      r.net.boots.only <- r.net.boots[inds1, 5:dim(r.net.boots)[2]]
      all.rates$r.net.boot.median <- as.numeric(apply(r.net.boots.only, 1, median, na.rm=TRUE))
      all.rates$r.net.boot.CI.L <- as.numeric(apply(r.net.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$r.net.boot.CI.U <- as.numeric(apply(r.net.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Gross growth rate (birth rate):
      b.boots.only <- r.gross.boots[inds1, 5:dim(r.gross.boots)[2]]
      all.rates$b.boot.median <- as.numeric(apply(b.boots.only, 1, median, na.rm=TRUE))
      all.rates$b.boot.CI.L <- as.numeric(apply(b.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$b.boot.CI.U <- as.numeric(apply(b.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Death rate (turnover):
      d.boots.only <- r.net.boots[inds1, 5:dim(r.net.boots)[2]] - r.gross.boots[inds1, 5:dim(r.gross.boots)[2]]
      all.rates$d.boot.median <- as.numeric(apply(d.boots.only, 1, median, na.rm=TRUE))
      all.rates$d.boot.CI.L <- as.numeric(apply(d.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$d.boot.CI.U <- as.numeric(apply(d.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Observed net C flux into biomass:
      all.rates$f.net.obs <- all.comparisons.pop$net.f.obs[inds1]

    #Observed gross growth rate (birth rate):
      all.rates$f.gross.obs <- all.comparisons$f.obs[inds1]

    #Observed death rate (turnover):
      all.rates$f.death.obs <- all.comparisons.pop$net.f.obs[inds1] - all.comparisons$f.obs[inds1]

    #Net C flux into biomass:
      f.net.boots.only <- f.net.boots[inds1, 5:dim(f.net.boots)[2]]
      all.rates$f.net.boot.median <- as.numeric(apply(f.net.boots.only, 1, median, na.rm=TRUE))
      all.rates$f.net.boot.CI.L <- as.numeric(apply(f.net.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$f.net.boot.CI.U <- as.numeric(apply(f.net.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Gross C flux into biomass:
      f.gross.boots.only <- f.gross.boots[inds1, 5:dim(f.gross.boots)[2]]
      all.rates$f.gross.boot.median <- as.numeric(apply(f.gross.boots.only, 1, median, na.rm=TRUE))
      all.rates$f.gross.boot.CI.L <- as.numeric(apply(f.gross.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$f.gross.boot.CI.U <- as.numeric(apply(f.gross.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #C flux into dead cells (turnover):
      f.death.boots.only <- f.net.boots[inds1, 5:dim(f.net.boots)[2]] - f.gross.boots[inds1, 5:dim(f.gross.boots)[2]]
      all.rates$f.death.boot.median <- as.numeric(apply(f.death.boots.only, 1, median, na.rm=TRUE))
      all.rates$f.death.boot.CI.L <- as.numeric(apply(f.death.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$f.death.boot.CI.U <- as.numeric(apply(f.death.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Net r addition check:
      r.net.add.check.boots.only <- b.boots.only + d.boots.only
      all.rates$r.net.add.check.boot.median <- as.numeric(apply(r.net.add.check.boots.only, 1, median, na.rm=TRUE))
      all.rates$r.net.add.check.boot.CI.L <- as.numeric(apply(r.net.add.check.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$r.net.add.check.boot.CI.U <- as.numeric(apply(r.net.add.check.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Net f addition check:
      f.net.add.check.boots.only <- f.gross.boots.only + f.death.boots.only
      all.rates$f.net.add.check.boot.median <- as.numeric(apply(f.net.add.check.boots.only, 1, median, na.rm=TRUE))
      all.rates$f.net.add.check.boot.CI.L <- as.numeric(apply(f.net.add.check.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$f.net.add.check.boot.CI.U <- as.numeric(apply(f.net.add.check.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Alternative calculation of death rate:
      days <- unique(Tcompare$days)
      #Create matrices for storing bootstrapped estimates of total copies / g soil for each taxon:
      taxa.tot.copies.g.soil.boots <- Q.LIGHT.0 <- matrix(NA, nrow=length(all.rates$taxonID), ncol=length(5:dim(r.gross.boots)[2]))
      #Fill the matrix with the bootstrapped estimates (random generation may differ from what was done in all.taxa.calcs.pop):
      set.seed(100)
      for (i in 1:length(all.rates$taxonID)){
        TiT12.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==all.rates$taxonID[i] & (ncopies.tube.melted$tmt=="16O" | ncopies.tube.melted$tmt=="18O"),]
        TiT12.tube.copies.out <- boot.TUBE.pop(X=TiT12.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
        TiT12.tube.copies.out.tot.copies.g.soil <- TiT12.tube.copies.out$boot.tot.copies / TiT12.tube.copies.out$boot.g.soil
        taxa.tot.copies.g.soil.boots[i,] <- apply(TiT12.tube.copies.out.tot.copies.g.soil, 1, mean, na.rm=TRUE)

        TiT0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==all.rates$taxonID[i] & ncopies.tube.melted$tmt=="Time0",]
        TiT0.tube.copies.out <- boot.TUBE.pop(X=TiT0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=100, CI=0.90, draws=1000)
        TiT0.tube.copies.out.tot.copies.g.soil <- TiT0.tube.copies.out$boot.tot.copies / TiT0.tube.copies.out$boot.g.soil
        Q.LIGHT.0[i,] <- apply(TiT0.tube.copies.out.tot.copies.g.soil, 1, mean, na.rm=TRUE)
      }
      Q.LIGHT.10 <- (1 / exp(r.gross.boots[inds1, 5:dim(r.gross.boots)[2]] * days)) * taxa.tot.copies.g.soil.boots
      d.alt.boots.only <- log(Q.LIGHT.10/Q.LIGHT.0) * (1/days)
      all.rates$d.alt.boot.median <- as.numeric(apply(d.alt.boots.only, 1, median, na.rm=TRUE))
      all.rates$d.alt.boot.CI.L <- as.numeric(apply(d.alt.boots.only, 1, quantile, probs=(1-CI)/2, na.rm=TRUE))
      all.rates$d.alt.boot.CI.U <- as.numeric(apply(d.alt.boots.only, 1, quantile, probs=1-((1-CI)/2), na.rm=TRUE))

    #Checking calculations:
      dev.off()
      dev.new(width=7.5, height=5.0)
      par(mfrow=c(2,3))
      obs.r.values <- c(all.rates$r.net.obs, all.rates$r.net.boot.median)
      obs.r.values.real <- obs.r.values[obs.r.values != Inf & obs.r.values != -Inf & !is.na(obs.r.values)]
      plot(all.rates$r.net.boot.median~all.rates$r.net.obs, xlim=c(min(obs.r.values.real), max(obs.r.values.real)), ylim=c(min(obs.r.values.real), max(obs.r.values.real)))
      abline(a=0, b=1)

      obs.b.values <- c(all.rates$b.obs, all.rates$b.boot.median)
      obs.b.values.real <- obs.b.values[obs.b.values != Inf & obs.b.values != -Inf & !is.na(obs.b.values)]
      plot(all.rates$b.boot.median~all.rates$b.obs, xlim=c(min(obs.b.values.real), max(obs.b.values.real)), ylim=c(min(obs.b.values.real), max(obs.b.values.real)))
      abline(a=0, b=1)
     
      obs.d.values <- c(all.rates$d.obs, all.rates$d.boot.median)
      obs.d.values.real <- obs.d.values[obs.d.values != Inf & obs.d.values != -Inf & !is.na(obs.d.values)]
      plot(all.rates$d.boot.median~all.rates$d.obs, xlim=c(min(obs.d.values.real), max(obs.d.values.real)), ylim=c(min(obs.d.values.real), max(obs.d.values.real)))
      abline(a=0, b=1)
      
      obs.f.values <- c(all.rates$f.net.obs, all.rates$f.net.boot.median)
      obs.f.values.real <- obs.f.values[obs.f.values != Inf & obs.f.values != -Inf & !is.na(obs.f.values)]
      plot(all.rates$f.net.boot.median~all.rates$f.net.obs, xlim=c(min(obs.f.values.real), max(obs.f.values.real)), ylim=c(min(obs.f.values.real), max(obs.f.values.real)))
      abline(a=0, b=1)

      obs.f.gross.values <- c(all.rates$f.gross.obs, all.rates$f.gross.boot.median)
      obs.f.gross.values.real <- obs.f.gross.values[obs.f.gross.values != Inf & obs.f.gross.values != -Inf & !is.na(obs.f.gross.values)]
      plot(all.rates$f.gross.boot.median~all.rates$f.gross.obs, xlim=c(min(obs.f.gross.values.real), max(obs.f.gross.values.real)), ylim=c(min(obs.f.gross.values.real), max(obs.f.gross.values.real)))
      abline(a=0, b=1)

      obs.f.death.values <- c(all.rates$f.death.obs, all.rates$f.death.boot.median)
      obs.f.death.values.real <- obs.f.death.values[obs.f.death.values != Inf & obs.f.death.values != -Inf & !is.na(obs.f.death.values)]
      plot(all.rates$f.death.boot.median~all.rates$f.death.obs, xlim=c(min(obs.f.death.values.real), max(obs.f.death.values.real)), ylim=c(min(obs.f.death.values.real), max(obs.f.death.values.real)))
      abline(a=0, b=1)
      par(mfrow=c(1,1))

      dev.new(width=7.5, height=7.5)
      par(mfrow=c(3,3))
      r.values <- c(all.rates$r.net.boot.median, all.rates$r.net.add.check.boot.median)
      r.values.real <- r.values[r.values != Inf & r.values != -Inf & !is.na(r.values)]
      plot(all.rates$r.net.add.check.boot.median~all.rates$r.net.boot.median, xlim=c(min(r.values.real), max(r.values.real)), ylim=c(min(r.values.real), max(r.values.real)))
      abline(a=0, b=1)

      r.CI.Ls <- c(all.rates$r.net.boot.CI.L, all.rates$r.net.add.check.boot.CI.L)
      r.CI.Ls.real <- r.CI.Ls[r.CI.Ls != Inf & r.CI.Ls != -Inf & !is.na(r.CI.Ls)]
      plot(all.rates$r.net.add.check.boot.CI.L~all.rates$r.net.boot.CI.L, xlim=c(min(r.CI.Ls.real), max(r.CI.Ls.real)), ylim=c(min(r.CI.Ls.real), max(r.CI.Ls.real)))
      abline(a=0, b=1)

      r.CI.Us <- c(all.rates$r.net.boot.CI.U, all.rates$r.net.add.check.boot.CI.U)
      r.CI.Us.real <- r.CI.Us[r.CI.Us != Inf & r.CI.Us != -Inf & !is.na(r.CI.Us)]
      plot(all.rates$r.net.add.check.boot.CI.U~all.rates$r.net.boot.CI.U, xlim=c(min(r.CI.Us.real), max(r.CI.Us.real)), ylim=c(min(r.CI.Us.real), max(r.CI.Us.real)))
      abline(a=0, b=1)

      f.values <- c(all.rates$f.net.boot.median, all.rates$f.net.add.check.boot.median)
      f.values.real <- f.values[f.values != Inf & f.values != -Inf & !is.na(f.values)]
      plot(all.rates$f.net.add.check.boot.median~all.rates$f.net.boot.median, xlim=c(min(f.values.real), max(f.values.real)), ylim=c(min(f.values.real), max(f.values.real)))
      abline(a=0, b=1)
    
      f.CI.Ls <- c(all.rates$f.net.boot.CI.L, all.rates$f.net.add.check.boot.CI.L)
      f.CI.Ls.real <- f.CI.Ls[f.CI.Ls != Inf & f.CI.Ls != -Inf & !is.na(f.CI.Ls)]
      plot(all.rates$f.net.add.check.boot.CI.L~all.rates$f.net.boot.CI.L, xlim=c(min(f.CI.Ls.real), max(f.CI.Ls.real)), ylim=c(min(f.CI.Ls.real), max(f.CI.Ls.real)))
      abline(a=0, b=1)

      f.CI.Us <- c(all.rates$f.net.boot.CI.U, all.rates$f.net.add.check.boot.CI.U)
      f.CI.Us.real <- f.CI.Us[f.CI.Us != Inf & f.CI.Us != -Inf & !is.na(f.CI.Us)]
      plot(all.rates$f.net.add.check.boot.CI.U~all.rates$f.net.boot.CI.U, xlim=c(min(f.CI.Us.real), max(f.CI.Us.real)), ylim=c(min(f.CI.Us.real), max(f.CI.Us.real)))
      abline(a=0, b=1)

      d.values <- c(all.rates$d.alt.boot.median, all.rates$d.boot.median)
      d.values.real <- d.values[d.values != Inf & d.values != -Inf & !is.na(d.values)]
      plot(all.rates$d.alt.boot.median~all.rates$d.boot.median, xlim=c(min(d.values.real), max(d.values.real)), ylim=c(min(d.values.real), max(d.values.real)))
      abline(a=0, b=1)

      d.CI.Ls <- c(all.rates$d.alt.boot.CI.L, all.rates$d.boot.CI.L)
      d.CI.Ls.real <- d.CI.Ls[d.CI.Ls != Inf & d.CI.Ls != -Inf & !is.na(d.CI.Ls)]
      plot(all.rates$d.alt.boot.CI.L~all.rates$d.boot.CI.L, xlim=c(min(d.CI.Ls.real), max(d.CI.Ls.real)), ylim=c(min(d.CI.Ls.real), max(d.CI.Ls.real)))
      abline(a=0, b=1)

      d.CI.Us <- c(all.rates$d.alt.boot.CI.U, all.rates$d.boot.CI.U)
      d.CI.Us.real <- d.CI.Us[d.CI.Us != Inf & d.CI.Us != -Inf & !is.na(d.CI.Us)]
      plot(all.rates$d.alt.boot.CI.U~all.rates$d.boot.CI.U, xlim=c(min(d.CI.Us.real), max(d.CI.Us.real)), ylim=c(min(d.CI.Us.real), max(d.CI.Us.real)))
      abline(a=0, b=1)
      par(mfrow=c(1,1))
    
    #Write the results (all.rates) to a text file:
      write.table(all.rates, "qSIP_output/TM_all_rates.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #}


#Import colors for phyla for use below:
  cols.for.phyla <- read.table("qSIP_data/TM_PhylaColors.txt", header=T, sep="\t", comment.char="")


#Graph the bootstrapped birth, death, and net growth and flux rates:
  #{
    #Growth & C flux rates - in units of r and C flux:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_growth&flux.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, 364), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.boot.CI.L, all.rates$f.death.boot.CI.L)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.boot.CI.U, all.rates$f.death.boot.CI.U)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000
  
      r.add.panel <- function(DATA){
        plot(y=1:364, x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20,21))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17,21))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.b, y0=tax.nums, x1=uppers.b, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.d, y0=tax.nums, x1=uppers.d, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }
  
      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:364, x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.gross <- curr.comp.ranked$f.gross.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.gross <- curr.comp.ranked$f.gross.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=lowers.gross/1000, y0=tax.nums, x1=uppers.gross/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=mids.gross/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.death <- curr.comp.ranked$f.death.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.death <- curr.comp.ranked$f.death.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=lowers.death/1000, y0=tax.nums, x1=uppers.death/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=mids.death/1000, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=x.max.f, y=364, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:364, x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100, x.max.f+100)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100), y0=tax.nums, x1=log10((uppers/1000)+100), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.gross <- curr.comp.ranked$f.gross.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.gross <- curr.comp.ranked$f.gross.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.gross/1000)+100), y0=tax.nums, x1=log10((uppers.gross/1000)+100), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.gross/1000)+100), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.death <- curr.comp.ranked$f.death.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.death <- curr.comp.ranked$f.death.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.death/1000)+100), y0=tax.nums, x1=log10((uppers.death/1000)+100), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.death/1000)+100), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100), y=364, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100)-((log10(x.max.f+100)-log10(x.min.f+100))*0.04), log10(x.max.f+100)+((log10(x.max.f+100)-log10(x.min.f+100))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*364, legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the observed birth, death, and (bootstrapped) net growth and flux rates:
  #{
    #Growth & C flux rates - in units of r and C flux:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_growth&flux_observed.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, 364), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.obs, all.rates$d.obs)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.obs, all.rates$d.obs)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000

      r.add.panel <- function(DATA){
        plot(y=1:364, x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20,21))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17,21))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:364, x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=mids.gross/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=mids.death/1000, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=x.max.f, y=364, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:364, x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100, x.max.f+100)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100), y0=tax.nums, x1=log10((uppers/1000)+100), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.gross/1000)+100), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.death/1000)+100), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100), y=364, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100)-((log10(x.max.f+100)-log10(x.min.f+100))*0.04), log10(x.max.f+100)+((log10(x.max.f+100)-log10(x.min.f+100))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:364, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*364, legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Quick look at the sensitivity of the results to the parameter U (taxon 190):
  #{
    #Calculate sensitivity to U (observed):
      T190T1 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="16O",]
      T190T2 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="18O",]
      T190ref <- data.melted[data.melted$taxon==190 & (data.melted$tmt=="16O"),]
      T190T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="Time0",]
      T190T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="16O",]
      T190T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="18O",]
      T190T0v12.r.out <- boot.r.pop(T0=T190T0.tube, Tt=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
      T190T0.tube.copies.out <- boot.TUBE.pop(X=T190T0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=100, CI=0.90, draws=1000)
      T190T12.tube.copies.out <- boot.TUBE.pop(X=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
      U.r.sens.T190.obs <- data.frame(U=seq(0.01, 1, 0.001))
      U.r.sens.T190.obs$tot.copies.g.soil.t0 <- mean(T190T0.tube.copies.out$obs.N$tot.copies / T190T0.tube.copies.out$obs.N$g.soil)
      U.r.sens.T190.obs$tot.copies.g.soil.t10 <- mean(T190T12.tube.copies.out$obs.N$tot.copies / T190T12.tube.copies.out$obs.N$g.soil)
      U.r.sens.T190.obs$light.copies.g.soil.t10 <- rep(NA, length(U.r.sens.T190.obs$U))
      U.r.sens.T190.obs$r.net <- T190T0v12.r.out$obs.r
      for (i in 1:length(U.r.sens.T190.obs$U)){
        T190T1v2.r.out <- boot.diff.r(X.light=T190T1, X.heavy=T190T2, X.reference=T190ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=U.r.sens.T190.obs$U[i], v.frac=50, CI=0.90, draws=1000)
        U.r.sens.T190.obs$light.copies.g.soil.t10[i] <- U.r.sens.T190.obs$tot.copies.g.soil.t10[i] * (1 / exp(T190T1v2.r.out$obs.r * 10))
        U.r.sens.T190.obs$r.gross[i] <- T190T1v2.r.out$obs.r
        U.r.sens.T190.obs$d[i] <- T190T0v12.r.out$obs.r - T190T1v2.r.out$obs.r
      }

    #Graph sensitivity of abundances to U (observed):
      dev.off()    
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_abundance_sensitivity_to_U_taxon190_obs.pdf", width=7.5, height=7.5)
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.r.sens.T190.obs$tot.copies.g.soil.t0, U.r.sens.T190.obs$tot.copies.g.soil.t10, U.r.sens.T190.obs$light.copies.g.soil.t10)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      y.min <- min(y.values)
      y.max <- max(y.values)*1.1

      plot(y=U.r.sens.T190.obs$tot.copies.g.soil.t10, x=U.r.sens.T190.obs$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max), main="Taxon 190")
        points(y=U.r.sens.T190.obs$tot.copies.g.soil.t10, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col=as.character(phyla.cols[12]), bg=as.character(phyla.cols[12]))
        points(y=U.r.sens.T190.obs$tot.copies.g.soil.t0, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col="green", bg="green")
        points(y=U.r.sens.T190.obs$light.copies.g.soil.t10, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col="gray30", bg="gray30")
        abline(h=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.008, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.008, las=1, cex.axis=0.6)
        mtext(expression(paste("Abundance (16S copies g soil"^-1, ")", sep="")), side=2, line=2.4, cex=0.75)
        legend(x=1, y=y.max, legend=c("total, time 10", "total (unlabeled), time 0", "unlabeled, time 10"), pch=21, col=c(as.character(phyla.cols[12]), "green", "gray30"), pt.bg=c(as.character(phyla.cols[12]), "green", "gray30"), bty="o", cex=0.6, xjust=1, yjust=1)

      dev.off()
  
    #Graph sensitivity of growth rates to U (observed):
      dev.off()    
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_growth_sensitivity_to_U_taxon190_obs.pdf", width=7.5, height=7.5)
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.r.sens.T190.obs$r.net, U.r.sens.T190.obs$r.gross, U.r.sens.T190.obs$d)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      # y.min <- min(y.values)
      # y.max <- max(y.values)
      y.min <- -1
      y.max <- 1

      plot(y=U.r.sens.T190.obs$r.net, x=U.r.sens.T190.obs$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max), main="Taxon 190")
        points(y=U.r.sens.T190.obs$r.net, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col=as.character(phyla.cols[12]), bg=as.character(phyla.cols[12]))
        points(y=U.r.sens.T190.obs$r.gross, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col=as.character(phyla.cols[12]), bg="white")
        points(y=U.r.sens.T190.obs$d, x=U.r.sens.T190.obs$U, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[12]))
        abline(h=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.008, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.008, las=1, cex.axis=0.6)
        mtext(expression(paste("day"^-1, sep="")), side=2, line=2.4, cex=0.75)
        legend(x=1, y=y.max, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)

      dev.off()
  
    #Calculate sensitivity to U (bootstrapping):
    T190T1 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="16O",]
    T190T2 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="18O",]
    T190ref <- data.melted[data.melted$taxon==190 & (data.melted$tmt=="16O"),]
    T190T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="Time0",]
    T190T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="16O",]
    T190T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="18O",]
    T190T0v12.r.out <- boot.r.pop(T0=T190T0.tube, Tt=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
    U.r.sens.T190.boot <- data.frame(U=seq(0.01, 1, 0.001))
    U.r.sens.T190.boot$r.net <- T190T0v12.r.out$boot.r.median
    for (i in 1:length(U.r.sens.T190.boot$U)){
      T190T1v2.r.out <- boot.diff.r(X.light=T190T1, X.heavy=T190T2, X.reference=T190ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=U.r.sens.T190.boot$U[i], v.frac=50, CI=0.90, draws=1000)
      U.r.sens.T190.boot$r.gross[i] <- T190T1v2.r.out$boot.r.median
      U.r.sens.T190.boot$d[i] <- median(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, na.rm=TRUE)
      U.r.sens.T190.boot$d.CI.L[i] <- quantile(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, probs=0.05, na.rm=TRUE)
      U.r.sens.T190.boot$d.CI.U[i] <- quantile(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, probs=0.95, na.rm=TRUE)
    }

    #Graph sensitivity of growth rates to U (bootstrapping):
      dev.off()    
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_growth_sensitivity_to_U_taxon190_boots.pdf", width=7.5, height=7.5)
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.r.sens.T190.boot$r.net, U.r.sens.T190.boot$r.gross, U.r.sens.T190.boot$d)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      # y.min <- min(y.values)
      # y.max <- max(y.values)
      y.min <- -1
      y.max <- 1

      plot(y=U.r.sens.T190.boot$r.net, x=U.r.sens.T190.boot$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max), main="Taxon 190")
        arrows(x0=U.r.sens.T190.boot$U, y0=U.r.sens.T190.boot$d.CI.L, x1=U.r.sens.T190.boot$U, y1=U.r.sens.T190.boot$d.CI.U, length=0, angle=90, code=3, col="gray30", lwd=0.5)
        points(y=U.r.sens.T190.boot$d, x=U.r.sens.T190.boot$U, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[12]))
        points(y=U.r.sens.T190.boot$r.net, x=U.r.sens.T190.boot$U, pch=21, cex=0.6, col=as.character(phyla.cols[12]), bg=as.character(phyla.cols[12]))
        points(y=U.r.sens.T190.boot$r.gross, x=U.r.sens.T190.boot$U, pch=21, cex=0.6, col=as.character(phyla.cols[12]), bg="white")
        abline(h=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.008, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.008, las=1, cex.axis=0.6)
        mtext(expression(paste("day"^-1, sep="")), side=2, line=2.4, cex=0.75)
        legend(x=1, y=y.max, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)

      dev.off()
  #}
  

#More in-depth analysis of the sensitivity to U (taxon 190):
  #{
    #Create two dataframes of relevant variables across a range of values for U:
      set.seed(100)
      T190T1 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="16O",]
      T190T2 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="18O",]
      T190ref <- data.melted[data.melted$taxon==190 & (data.melted$tmt=="16O"),]
      T190T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="Time0",]
      T190T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="16O",]
      T190T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="18O",]
      T190T1.boot.out <- boot.WAD.func(X=T190T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
      T190T2.boot.out <- boot.WAD.func(X=T190T2, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
      T190ref.MW.out <- MW.calc(X=T190ref, vars=c("density.g.ml", "copies", "tube"))
      T190T0v12.r.out <- boot.r.pop(T0=T190T0.tube, Tt=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000)
      T190T0.tube.copies.out <- boot.TUBE.pop(X=T190T0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=100, CI=0.90, draws=1000)
      T190T12.tube.copies.out <- boot.TUBE.pop(X=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
      U.sens.MW.T190 <- data.frame(U=seq(0.01, 1, 0.01)) 
      U.sens.MW.T190$MW.heavy <- rep(NA, length(U.sens.MW.T190$U))
      U.sens.MW.T190$MW.light <- T190ref.MW.out$MW
      U.sens.MW.T190$MW.obs.labeled <- T190ref.MW.out$MW * (T190T2.boot.out$obs.wad.mean/T190T1.boot.out$obs.wad.mean)
      U.sens.MW.T190 <- data.frame(U.sens.MW.T190, matrix(NA, nrow=length(U.sens.MW.T190$U), ncol=1000))
      names(U.sens.MW.T190)[5:1004] <- paste("MW.boot.labeled.", 1:1000, sep="")
      U.sens.T190 <- data.frame(U=U.sens.MW.T190$U)
      U.sens.T190$tot.copies.g.soil.t0.obs <- mean(T190T0.tube.copies.out$obs.N$tot.copies / T190T0.tube.copies.out$obs.N$g.soil)
      U.sens.T190$tot.copies.g.soil.t10.obs <- mean(T190T12.tube.copies.out$obs.N$tot.copies / T190T12.tube.copies.out$obs.N$g.soil)
      U.sens.T190$light.copies.g.soil.t10.obs <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$r.net.obs <- T190T0v12.r.out$obs.r
      U.sens.T190$r.gross.obs <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$d.obs <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$tot.copies.g.soil.t0.boot.median <- median(apply(T190T0.tube.copies.out$boot.tot.copies / T190T0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), na.rm=TRUE)
      U.sens.T190$tot.copies.g.soil.t0.boot.CI.L <- quantile(apply(T190T0.tube.copies.out$boot.tot.copies / T190T0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=0.05, na.rm=TRUE)
      U.sens.T190$tot.copies.g.soil.t0.boot.CI.U <- quantile(apply(T190T0.tube.copies.out$boot.tot.copies / T190T0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=0.95, na.rm=TRUE)
      U.sens.T190$tot.copies.g.soil.t10.boot.median <- median(apply(T190T12.tube.copies.out$boot.tot.copies / T190T12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), na.rm=TRUE)
      U.sens.T190$tot.copies.g.soil.t10.boot.CI.L <- quantile(apply(T190T12.tube.copies.out$boot.tot.copies / T190T12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=0.05, na.rm=TRUE)
      U.sens.T190$tot.copies.g.soil.t10.boot.CI.U <- quantile(apply(T190T12.tube.copies.out$boot.tot.copies / T190T12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=0.95, na.rm=TRUE)
      U.sens.T190$light.copies.g.soil.t10.boot.median <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$light.copies.g.soil.t10.boot.CI.L <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$light.copies.g.soil.t10.boot.CI.U <- rep(NA, length(U.sens.T190$U))
      U.sens.T190$r.net.boot.median <- T190T0v12.r.out$boot.r.median
      U.sens.T190$r.net.boot.CI.L <- T190T0v12.r.out$boot.r.CI[1]
      U.sens.T190$r.net.boot.CI.U <- T190T0v12.r.out$boot.r.CI[2]
      system.time(
      for (i in 1:length(U.sens.T190$U)){
        U.sens.MW.T190$MW.heavy[i] <- T190ref.MW.out$MW + (T190ref.MW.out$Oatoms*2*U.sens.T190$U[i])
        U.sens.MW.T190[i,5:1004] <- T190ref.MW.out$MW * (T190T2.boot.out$boot.wads/T190T1.boot.out$boot.wads)
        T190T1v2.r.out <- boot.diff.r(X.light=T190T1, X.heavy=T190T2, X.reference=T190ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=U.sens.T190$U[i], v.frac=50, CI=0.90, draws=1000)
        U.sens.T190$light.copies.g.soil.t10.obs[i] <- U.sens.T190$tot.copies.g.soil.t10.obs[i] * (1 / exp(T190T1v2.r.out$obs.r * 10))
        U.sens.T190$r.gross.obs[i] <- T190T1v2.r.out$obs.r
        U.sens.T190$d.obs[i] <- T190T0v12.r.out$obs.r - T190T1v2.r.out$obs.r
        U.sens.T190$light.copies.g.soil.t10.boot.median[i] <- median(U.sens.T190$tot.copies.g.soil.t10.obs[i] * (1 / exp(T190T1v2.r.out$boot.r * 10)), na.rm=TRUE)
        U.sens.T190$light.copies.g.soil.t10.boot.CI.L[i] <- quantile(U.sens.T190$tot.copies.g.soil.t10.obs[i] * (1 / exp(T190T1v2.r.out$boot.r * 10)), probs=0.05, na.rm=TRUE)
        U.sens.T190$light.copies.g.soil.t10.boot.CI.U[i] <- quantile(U.sens.T190$tot.copies.g.soil.t10.obs[i] * (1 / exp(T190T1v2.r.out$boot.r * 10)), probs=0.95, na.rm=TRUE)
        U.sens.T190$r.gross.boot.median[i] <- T190T1v2.r.out$boot.r.median
        U.sens.T190$r.gross.boot.CI.L[i] <- T190T1v2.r.out$boot.r.CI[1]
        U.sens.T190$r.gross.boot.CI.U[i] <- T190T1v2.r.out$boot.r.CI[2]
        U.sens.T190$d.boot.median[i] <- median(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, na.rm=TRUE)
        U.sens.T190$d.boot.CI.L[i] <- quantile(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, probs=0.05, na.rm=TRUE)
        U.sens.T190$d.boot.CI.U[i] <- quantile(T190T0v12.r.out$boot.r - T190T1v2.r.out$boot.r, probs=0.95, na.rm=TRUE)
      }
      )
      # summary(U.sens.MW.T190)
      # summary(U.sens.T190)

    #Graphs of relevant variables across a range of values for U:
      dev.off()    
      # dev.new(width=8.5, height=11)
      pdf(file="qSIP_output/Figures/TM_U_sensitivity_taxon190.pdf", width=8.5, height=11)
      layout( rbind(c(1,1,1,1,1,2,2,2,2,2),
                    c(3,3,4,4,5,5,6,6,7,7),
                    c(8,8,9,9,10,10,11,11,12,12),
                    c(13,13,13,13,13,14,14,14,14,14)),
              widths=lcm(2.54*rep(0.85, 10)),
              heights=lcm(2.54*c(4,1.5,1.5,4)),
              respect=T)
      # layout.show(n=14)
      selected.Us <- seq(0.1,1,length.out=10)
      inds <- round(U.sens.MW.T190$U, 5) %in% round(selected.Us, 5)
      #Plot 1: growth rate sensitivity to U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.sens.T190$r.net.obs, U.sens.T190$r.gross.obs, U.sens.T190$d.obs, U.sens.T190$r.net.boot.median, U.sens.T190$r.net.boot.CI.L, U.sens.T190$r.net.boot.CI.U, U.sens.T190$r.gross.boot.median, U.sens.T190$r.gross.boot.CI.L, U.sens.T190$r.gross.boot.CI.U, U.sens.T190$d.boot.median, U.sens.T190$d.boot.CI.L, U.sens.T190$d.boot.CI.U)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      y.min <- min(y.values)
      y.max <- max(y.values)
      plot(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$d.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$d.boot.CI.U, length=0, angle=90, code=3, col="dodgerblue", lwd=1.5)
        # arrows(x0=U.sens.T190$U[inds], y0=U.sens.T190$d.boot.CI.L[inds], x1=U.sens.T190$U[inds], y1=U.sens.T190$d.boot.CI.U[inds], length=0, angle=90, code=3, col="purple", lwd=1.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$r.net.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$r.net.boot.CI.U, length=0, angle=90, code=3, col="tomato", lwd=0.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$r.gross.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$r.gross.boot.CI.U, length=0, angle=90, code=3, col="limegreen", lwd=1)
        points(y=U.sens.T190$r.net.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="tomato")
        lines(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, lwd=2, col="yellow")
        points(y=U.sens.T190$r.gross.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="limegreen")
        lines(y=U.sens.T190$r.gross.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$r.gross.obs, x=U.sens.T190$U, lwd=2, col="limegreen")
        points(y=U.sens.T190$d.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="dodgerblue")
        # points(y=U.sens.T190$d.boot.median[inds], x=U.sens.T190$U[inds], pch=21, cex=0.6, col="black", bg="purple")
        lines(y=U.sens.T190$d.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$d.obs, x=U.sens.T190$U, lwd=2, col="dodgerblue")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("day"^-1, sep="")), side=2, line=2.4, cex=0.75)
        par(xpd=NA)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col=c("black","white","black","white","black","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col=c("yellow","white","limegreen","white","dodgerblue","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        par(xpd=FALSE)
        mtext("Taxon 190", side=3, line=0, cex=1)

      #Plot 2: abundance sensitivity to U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.sens.T190$tot.copies.g.soil.t0.obs, U.sens.T190$tot.copies.g.soil.t10.obs, U.sens.T190$light.copies.g.soil.t10.obs, U.sens.T190$tot.copies.g.soil.t0.boot.median, U.sens.T190$tot.copies.g.soil.t0.boot.CI.L, U.sens.T190$tot.copies.g.soil.t0.boot.CI.U, U.sens.T190$tot.copies.g.soil.t10.boot.median, U.sens.T190$tot.copies.g.soil.t10.boot.CI.L, U.sens.T190$tot.copies.g.soil.t10.boot.CI.U, U.sens.T190$light.copies.g.soil.t10.boot.median, U.sens.T190$light.copies.g.soil.t10.boot.CI.L, U.sens.T190$light.copies.g.soil.t10.boot.CI.U)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      y.min <- min(y.values)
      # y.max <- max(y.values)
      y.max <- 2*unique(U.sens.T190$tot.copies.g.soil.t10.obs)
      plot(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$light.copies.g.soil.t10.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$light.copies.g.soil.t10.boot.CI.U, length=0, angle=90, code=3, col="dodgerblue", lwd=1.5)
        # arrows(x0=U.sens.T190$U[inds], y0=U.sens.T190$light.copies.g.soil.t10.boot.CI.L[inds], x1=U.sens.T190$U[inds], y1=U.sens.T190$light.copies.g.soil.t10.boot.CI.U[inds], length=0, angle=90, code=3, col="purple", lwd=1.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$tot.copies.g.soil.t10.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$tot.copies.g.soil.t10.boot.CI.U, length=0, angle=90, code=3, col="tomato", lwd=0.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$tot.copies.g.soil.t0.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$tot.copies.g.soil.t0.boot.CI.U, length=0, angle=90, code=3, col="limegreen", lwd=1)
        points(y=U.sens.T190$tot.copies.g.soil.t10.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="tomato")
        lines(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2, col="yellow")
        points(y=U.sens.T190$tot.copies.g.soil.t0.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="limegreen")
        lines(y=U.sens.T190$tot.copies.g.soil.t0.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$tot.copies.g.soil.t0.obs, x=U.sens.T190$U, lwd=2, col="limegreen")
        points(y=U.sens.T190$light.copies.g.soil.t10.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="dodgerblue")
        # points(y=U.sens.T190$light.copies.g.soil.t10.boot.median[inds], x=U.sens.T190$U[inds], pch=21, cex=0.6, col="black", bg="purple")
        lines(y=U.sens.T190$light.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$light.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2, col="dodgerblue")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        par(xpd=NA)
        mtext(expression(paste("Abundance (16S copies g soil"^-1, ")", sep="")), side=2, line=2.9, cex=0.75)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("black","white","black","white","black","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("yellow","white","limegreen","white","dodgerblue","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        par(xpd=FALSE)

      #Plots 3-12: histograms of observed molecular weights in 18O treatment at different values of U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      for (i in 1:length(selected.Us)){
        MW.boots <- as.numeric(U.sens.MW.T190[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5), 5:1004])
        hist(MW.boots, xlab="", ylab="", xaxt="n", yaxt="n", main="")
        abline(v=U.sens.MW.T190$MW.light[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, col="blue")
        abline(v=U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, col="red")
        rect(xleft=U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], ybottom=-5000, xright=5000, ytop=5000, border=NA, col=rgb(255, 0, 0, alpha=0.4*255, maxColorValue=255))
        # abline(v=U.sens.MW.T190$MW.obs.labeled[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, lty=2, col="red")
        arrows(x0=quantile(MW.boots, probs=0.05, na.rm=TRUE), y0=0.125*max(hist(MW.boots, plot=FALSE)$counts), x1=quantile(MW.boots, probs=0.95, na.rm=TRUE), y1=0.125*max(hist(MW.boots, plot=FALSE)$counts), length=0, angle=90, code=3, col="limegreen", lwd=2.5)
        points(x=median(MW.boots, na.rm=TRUE), y=0.125*max(hist(MW.boots, plot=FALSE)$counts), pch=21, cex=0.7, col="black", bg="limegreen")
        MW.boots.remaining <- MW.boots[MW.boots < U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)]]
        arrows(x0=quantile(MW.boots.remaining, probs=0.05, na.rm=TRUE), y0=0.25*max(hist(MW.boots, plot=FALSE)$counts), x1=quantile(MW.boots.remaining, probs=0.95, na.rm=TRUE), y1=0.25*max(hist(MW.boots, plot=FALSE)$counts), length=0, angle=90, code=3, col="purple", lwd=2.5)
        points(x=median(MW.boots.remaining, na.rm=TRUE), y=0.25*max(hist(MW.boots, plot=FALSE)$counts), pch=21, cex=0.7, col="black", bg="purple")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("MW (g mol"^-1, ")", sep="")), side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext("Frequency", side=2, line=2.4, cex=0.75)
        mtext(paste("U = ", format(selected.Us, digits=2)[i], sep=""), side=3, line=0, cex=0.75)
      }

      #Plot 13: bias in MW versus U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.min <- min(as.numeric(U.sens.MW.T190[1,5:1004]), na.rm=TRUE) - U.sens.MW.T190$MW.obs.labeled[1]
      y.max <- max(as.numeric(U.sens.MW.T190[(dim(U.sens.MW.T190)[1]),5:1004]), na.rm=TRUE) - U.sens.MW.T190$MW.obs.labeled[(dim(U.sens.MW.T190)[1])]
      plot(y=0, x=U.sens.MW.T190$U[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
      abline(v=0.327, lty=2, col="black")
      abline(h=0, col="black")
      for (i in 1:length(U.sens.MW.T190$U)){
        MW.boots <- as.numeric(U.sens.MW.T190[U.sens.MW.T190$U == U.sens.MW.T190$U[i], 5:1004])
        MW.boots.remaining <- MW.boots[MW.boots < U.sens.MW.T190$MW.heavy[U.sens.MW.T190$U == U.sens.MW.T190$U[i]]]
        MW.bias <- MW.boots.remaining - U.sens.MW.T190$MW.obs.labeled[U.sens.MW.T190$U == U.sens.MW.T190$U[i]]
        arrows(x0=U.sens.MW.T190$U[i], y0=quantile(MW.bias, probs=0.05, na.rm=TRUE), x1=U.sens.MW.T190$U[i], y1=quantile(MW.bias, probs=0.95, na.rm=TRUE), length=0, angle=90, code=3, col="purple", lwd=1.5)
        points(y=median(MW.bias,na.rm=TRUE), x=U.sens.MW.T190$U[i], pch=21, cex=0.6, col="black", bg="purple")
      }
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("Bias in molecular weight (g mol"^-1, ")", sep="")), side=2, line=2.4, cex=0.75)

      #Plot 14: bias in abundance of unlabeled copies at time 10 versus U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      Q.L.10.bias <- U.sens.T190$light.copies.g.soil.t10.boot.median - U.sens.T190$light.copies.g.soil.t10.obs
      y.min <- min(Q.L.10.bias, na.rm=TRUE)
      y.max <- max(Q.L.10.bias, na.rm=TRUE)
      plot(y=Q.L.10.bias, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        points(y=Q.L.10.bias, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="purple")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("Bias in abundance (16S copies g soil"^-1, ")", sep="")), side=2, line=2.4, cex=0.75)

      dev.off()
  #}


#More in-depth analysis of the sensitivity to U (all taxa):
  #{
    #Create a data frame with these 5 columns for the sensitivity analysis for all taxa:
    # taxon
    # Q.light.0.obs
    # Q.light.0.boot.median
    # Q.light.10.obs
    # Q.light.10.boot.median
    # Q.light.10.obs <= Q.light.0.obs @ 32.7?
    # Q.light.10.boot.median <= Q.light.0.boot.median @ 32.7?
    # range in U for which Q.light.10.obs <= Q.light.0.obs
    # range in U for which Q.light.10.boot.median <= Q.light.0.boot.median
    set.seed(100)
    system.time(U.sens.T190.list <- U.sens.func(DATA=data.melted, DATA.POP=ncopies.tube.melted, taxonID=190, time0="Time0", tmt1="16O", tmt2="18O", M.soil=Sdat, iso.compare, days=10, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000, sens.seq=seq(0.01, 1, 0.01)))
      names(U.sens.T190.list)
      head(U.sens.T190.list$U.sens)
      head(U.sens.T190.list[[1]])
      sum(U.sens.T190.list$U.sens != U.sens.T190.list[[1]], na.rm=TRUE)

      sum(U.sens.T190.list$U.sens != U.sens.T190, na.rm=TRUE)
      
      U.sens.T190.list$U.sens == U.sens.T190
      
      data.frame(U.sens.T190.list$U.sens$light.copies.g.soil.tT.boot.CI.L, U.sens.T190$light.copies.g.soil.t10.boot.CI.L)
      U.sens.T190.list$U.sens$light.copies.g.soil.tT.boot.CI.L - U.sens.T190$light.copies.g.soil.t10.boot.CI.L
      
      data.frame(U.sens.T190.list$U.sens$tot.copies.g.soil.t0.boot.CI.L, U.sens.T190$tot.copies.g.soil.t0.boot.CI.L)
      U.sens.T190.list$U.sens$tot.copies.g.soil.t0.boot.CI.L - U.sens.T190$tot.copies.g.soil.t0.boot.CI.L
      
      data.frame(U.sens.T190.list$U.sens$d.boot.CI.L, U.sens.T190$d.boot.CI.L)
      U.sens.T190.list$U.sens$d.boot.CI.L - U.sens.T190$d.boot.CI.L
      
      
      sum(U.sens.T190.list$U.sens.MW != U.sens.MW.T190, na.rm=TRUE)
      sum(U.sens.T190.list$U.sens.MW != U.sens.MW.T190)
    
    
    
    
        DATA=data.melted
        DATA.POP=ncopies.tube.melted
        taxonID=190
        time0="Time0"
        tmt1="16O"
        tmt2="18O"
        M.soil=Sdat
        iso.compare="18O"
        days=10
        vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil")
        growth.model="exponential"
        vol=c(100, 50)
        CI=0.90
        draws=1000
        sens.seq=seq(0.01, 1, 0.01)


    #Define a finction to create two dataframes of relevant variables across a range of values for U:
      U.sens.func <- function(DATA, DATA.POP, taxonID, time0, tmt1, tmt2, M.soil, iso.compare, days, vars=c("taxon", "density", "copies", "tube", "trt.code", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000, sens.seq=seq(0.01, 1, 0.01)){
        TAXONT1 <- DATA[DATA[,vars[1]]==taxonID & DATA[,vars[5]]==tmt1,]
        TAXONT2 <- DATA[DATA[,vars[1]]==taxonID & DATA[,vars[5]]==tmt2,]
        TAXONref <- DATA[DATA[,vars[1]]==taxonID & DATA[,vars[5]]==tmt1,]
        TAXONT0.tube <- DATA.POP[DATA.POP[,vars[1]]==taxonID & DATA.POP[,vars[5]]==time0,]
        TAXONT1.tube <- DATA.POP[DATA.POP[,vars[1]]==taxonID & DATA.POP[,vars[5]]==tmt1,]
        TAXONT2.tube <- DATA.POP[DATA.POP[,vars[1]]==taxonID & DATA.POP[,vars[5]]==tmt2,]
        TAXONT1.boot.out <- boot.WAD.func(X=TAXONT1, vars=vars[2:4], CI=CI, draws=draws)
        TAXONT2.boot.out <- boot.WAD.func(X=TAXONT2, vars=vars[2:4], CI=CI, draws=draws)
        TAXONref.MW.out <- MW.calc(X=TAXONref, vars=vars[2:4])
        TAXONT0v12.r.out <- boot.r.pop(T0=TAXONT0.tube, Tt=rbind(TAXONT1.tube, TAXONT2.tube), M.soil=M.soil, days=days, vars=vars[3:6], growth.model=growth.model, vol=vol, CI=CI, draws=draws)
        TAXONT0.tube.copies.out <- boot.TUBE.pop(X=TAXONT0.tube, M.soil=M.soil, vars=vars[c(3,4,6)], vol=vol[1], CI=CI, draws=draws)
        TAXONT12.tube.copies.out <- boot.TUBE.pop(X=rbind(TAXONT1.tube, TAXONT2.tube), M.soil=M.soil, vars=vars[c(3,4,6)], vol=vol[2], CI=CI, draws=draws)
        U.sens.MW.TAXON <- data.frame(U=sens.seq)
        U.sens.MW.TAXON$MW.heavy <- rep(NA, length(U.sens.MW.TAXON$U))
        U.sens.MW.TAXON$MW.light <- TAXONref.MW.out$MW
        U.sens.MW.TAXON$MW.obs.labeled <- TAXONref.MW.out$MW * (TAXONT2.boot.out$obs.wad.mean/TAXONT1.boot.out$obs.wad.mean)
        U.sens.MW.TAXON <- data.frame(U.sens.MW.TAXON, matrix(NA, nrow=length(U.sens.MW.TAXON$U), ncol=draws))
        names(U.sens.MW.TAXON)[5:(draws+4)] <- paste("MW.boot.labeled.", 1:draws, sep="")
        U.sens.TAXON <- data.frame(U=U.sens.MW.TAXON$U)
        U.sens.TAXON$tot.copies.g.soil.t0.obs <- mean(TAXONT0.tube.copies.out$obs.N$tot.copies / TAXONT0.tube.copies.out$obs.N$g.soil)
        U.sens.TAXON$tot.copies.g.soil.tT.obs <- mean(TAXONT12.tube.copies.out$obs.N$tot.copies / TAXONT12.tube.copies.out$obs.N$g.soil)
        U.sens.TAXON$light.copies.g.soil.tT.obs <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$r.net.obs <- TAXONT0v12.r.out$obs.r
        U.sens.TAXON$r.gross.obs <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$d.obs <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$tot.copies.g.soil.t0.boot.median <- median(apply(TAXONT0.tube.copies.out$boot.tot.copies / TAXONT0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), na.rm=TRUE)
        U.sens.TAXON$tot.copies.g.soil.t0.boot.CI.L <- quantile(apply(TAXONT0.tube.copies.out$boot.tot.copies / TAXONT0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=(1-CI)/2, na.rm=TRUE)
        U.sens.TAXON$tot.copies.g.soil.t0.boot.CI.U <- quantile(apply(TAXONT0.tube.copies.out$boot.tot.copies / TAXONT0.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=1-((1-CI)/2), na.rm=TRUE)
        U.sens.TAXON$tot.copies.g.soil.tT.boot.median <- median(apply(TAXONT12.tube.copies.out$boot.tot.copies / TAXONT12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), na.rm=TRUE)
        U.sens.TAXON$tot.copies.g.soil.tT.boot.CI.L <- quantile(apply(TAXONT12.tube.copies.out$boot.tot.copies / TAXONT12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=(1-CI)/2, na.rm=TRUE)
        U.sens.TAXON$tot.copies.g.soil.tT.boot.CI.U <- quantile(apply(TAXONT12.tube.copies.out$boot.tot.copies / TAXONT12.tube.copies.out$boot.g.soil, 1, mean, na.rm=TRUE), probs=1-((1-CI)/2), na.rm=TRUE)
        U.sens.TAXON$light.copies.g.soil.tT.boot.median <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$light.copies.g.soil.tT.boot.CI.L <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$light.copies.g.soil.tT.boot.CI.U <- rep(NA, length(U.sens.TAXON$U))
        U.sens.TAXON$r.net.boot.median <- TAXONT0v12.r.out$boot.r.median
        U.sens.TAXON$r.net.boot.CI.L <- TAXONT0v12.r.out$boot.r.CI[1]
        U.sens.TAXON$r.net.boot.CI.U <- TAXONT0v12.r.out$boot.r.CI[2]
        for (i in 1:length(U.sens.TAXON$U)){
          U.sens.MW.TAXON$MW.heavy[i] <- TAXONref.MW.out$MW + (TAXONref.MW.out$Oatoms*2*U.sens.TAXON$U[i])
          U.sens.MW.TAXON[i,5:(draws+4)] <- TAXONref.MW.out$MW * (TAXONT2.boot.out$boot.wads/TAXONT1.boot.out$boot.wads)
          TAXONT1v2.r.out <- boot.diff.r(X.light=TAXONT1, X.heavy=TAXONT2, X.reference=TAXONref, M.soil=M.soil, iso.compare=iso.compare, days=days, vars=vars[2:6], growth.model=growth.model, prop.O.from.water=U.sens.TAXON$U[i], v.frac=vol[2], CI=CI, draws=draws)
          U.sens.TAXON$light.copies.g.soil.tT.obs[i] <- U.sens.TAXON$tot.copies.g.soil.tT.obs[i] * (1 / exp(TAXONT1v2.r.out$obs.r * days))
          U.sens.TAXON$r.gross.obs[i] <- TAXONT1v2.r.out$obs.r
          U.sens.TAXON$d.obs[i] <- TAXONT0v12.r.out$obs.r - TAXONT1v2.r.out$obs.r
          U.sens.TAXON$light.copies.g.soil.tT.boot.median[i] <- median(U.sens.TAXON$tot.copies.g.soil.tT.obs[i] * (1 / exp(TAXONT1v2.r.out$boot.r * days)), na.rm=TRUE)
          U.sens.TAXON$light.copies.g.soil.tT.boot.CI.L[i] <- quantile(U.sens.TAXON$tot.copies.g.soil.tT.obs[i] * (1 / exp(TAXONT1v2.r.out$boot.r * days)), probs=(1-CI)/2, na.rm=TRUE)
          U.sens.TAXON$light.copies.g.soil.tT.boot.CI.U[i] <- quantile(U.sens.TAXON$tot.copies.g.soil.tT.obs[i] * (1 / exp(TAXONT1v2.r.out$boot.r * days)), probs=1-((1-CI)/2), na.rm=TRUE)
          U.sens.TAXON$r.gross.boot.median[i] <- TAXONT1v2.r.out$boot.r.median
          U.sens.TAXON$r.gross.boot.CI.L[i] <- TAXONT1v2.r.out$boot.r.CI[1]
          U.sens.TAXON$r.gross.boot.CI.U[i] <- TAXONT1v2.r.out$boot.r.CI[2]
          U.sens.TAXON$d.boot.median[i] <- median(TAXONT0v12.r.out$boot.r - TAXONT1v2.r.out$boot.r, na.rm=TRUE)
          U.sens.TAXON$d.boot.CI.L[i] <- quantile(TAXONT0v12.r.out$boot.r - TAXONT1v2.r.out$boot.r, probs=(1-CI)/2, na.rm=TRUE)
          U.sens.TAXON$d.boot.CI.U[i] <- quantile(TAXONT0v12.r.out$boot.r - TAXONT1v2.r.out$boot.r, probs=1-((1-CI)/2), na.rm=TRUE)
        }
        return(list(U.sens=U.sens.TAXON, U.sens.MW=U.sens.MW.TAXON))
      }


    #Graphs of relevant variables across a range of values for U:
      dev.off()    
      # dev.new(width=8.5, height=11)
      pdf(file="qSIP_output/Figures/TM_U_sensitivity_taxon190.pdf", width=8.5, height=11)
      layout( rbind(c(1,1,1,1,1,2,2,2,2,2),
                    c(3,3,4,4,5,5,6,6,7,7),
                    c(8,8,9,9,10,10,11,11,12,12),
                    c(13,13,13,13,13,14,14,14,14,14)),
              widths=lcm(2.54*rep(0.85, 10)),
              heights=lcm(2.54*c(4,1.5,1.5,4)),
              respect=T)
      # layout.show(n=14)
      selected.Us <- seq(0.1,1,length.out=10)
      inds <- round(U.sens.MW.T190$U, 5) %in% round(selected.Us, 5)
      #Plot 1: growth rate sensitivity to U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.sens.T190$r.net.obs, U.sens.T190$r.gross.obs, U.sens.T190$d.obs, U.sens.T190$r.net.boot.median, U.sens.T190$r.net.boot.CI.L, U.sens.T190$r.net.boot.CI.U, U.sens.T190$r.gross.boot.median, U.sens.T190$r.gross.boot.CI.L, U.sens.T190$r.gross.boot.CI.U, U.sens.T190$d.boot.median, U.sens.T190$d.boot.CI.L, U.sens.T190$d.boot.CI.U)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      y.min <- min(y.values)
      y.max <- max(y.values)
      plot(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$d.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$d.boot.CI.U, length=0, angle=90, code=3, col="dodgerblue", lwd=1.5)
        # arrows(x0=U.sens.T190$U[inds], y0=U.sens.T190$d.boot.CI.L[inds], x1=U.sens.T190$U[inds], y1=U.sens.T190$d.boot.CI.U[inds], length=0, angle=90, code=3, col="purple", lwd=1.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$r.net.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$r.net.boot.CI.U, length=0, angle=90, code=3, col="tomato", lwd=0.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$r.gross.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$r.gross.boot.CI.U, length=0, angle=90, code=3, col="limegreen", lwd=1)
        points(y=U.sens.T190$r.net.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="tomato")
        lines(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$r.net.obs, x=U.sens.T190$U, lwd=2, col="yellow")
        points(y=U.sens.T190$r.gross.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="limegreen")
        lines(y=U.sens.T190$r.gross.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$r.gross.obs, x=U.sens.T190$U, lwd=2, col="limegreen")
        points(y=U.sens.T190$d.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="dodgerblue")
        # points(y=U.sens.T190$d.boot.median[inds], x=U.sens.T190$U[inds], pch=21, cex=0.6, col="black", bg="purple")
        lines(y=U.sens.T190$d.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$d.obs, x=U.sens.T190$U, lwd=2, col="dodgerblue")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("day"^-1, sep="")), side=2, line=2.4, cex=0.75)
        par(xpd=NA)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col=c("black","white","black","white","black","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col=c("yellow","white","limegreen","white","dodgerblue","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("net r (obs)", "net r (boot)", "gross r (obs)", "gross r (boot)", "death (obs)", "death (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        par(xpd=FALSE)
        mtext("Taxon 190", side=3, line=0, cex=1)

      #Plot 2: abundance sensitivity to U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.values <- c(U.sens.T190$tot.copies.g.soil.t0.obs, U.sens.T190$tot.copies.g.soil.t10.obs, U.sens.T190$light.copies.g.soil.t10.obs, U.sens.T190$tot.copies.g.soil.t0.boot.median, U.sens.T190$tot.copies.g.soil.t0.boot.CI.L, U.sens.T190$tot.copies.g.soil.t0.boot.CI.U, U.sens.T190$tot.copies.g.soil.t10.boot.median, U.sens.T190$tot.copies.g.soil.t10.boot.CI.L, U.sens.T190$tot.copies.g.soil.t10.boot.CI.U, U.sens.T190$light.copies.g.soil.t10.boot.median, U.sens.T190$light.copies.g.soil.t10.boot.CI.L, U.sens.T190$light.copies.g.soil.t10.boot.CI.U)
      y.values <- y.values[y.values != -Inf & y.values != Inf & !is.na(y.values)]
      y.min <- min(y.values)
      # y.max <- max(y.values)
      y.max <- 2*unique(U.sens.T190$tot.copies.g.soil.t10.obs)
      plot(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$light.copies.g.soil.t10.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$light.copies.g.soil.t10.boot.CI.U, length=0, angle=90, code=3, col="dodgerblue", lwd=1.5)
        # arrows(x0=U.sens.T190$U[inds], y0=U.sens.T190$light.copies.g.soil.t10.boot.CI.L[inds], x1=U.sens.T190$U[inds], y1=U.sens.T190$light.copies.g.soil.t10.boot.CI.U[inds], length=0, angle=90, code=3, col="purple", lwd=1.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$tot.copies.g.soil.t10.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$tot.copies.g.soil.t10.boot.CI.U, length=0, angle=90, code=3, col="tomato", lwd=0.5)
        arrows(x0=U.sens.T190$U, y0=U.sens.T190$tot.copies.g.soil.t0.boot.CI.L, x1=U.sens.T190$U, y1=U.sens.T190$tot.copies.g.soil.t0.boot.CI.U, length=0, angle=90, code=3, col="limegreen", lwd=1)
        points(y=U.sens.T190$tot.copies.g.soil.t10.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="tomato")
        lines(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$tot.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2, col="yellow")
        points(y=U.sens.T190$tot.copies.g.soil.t0.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="limegreen")
        lines(y=U.sens.T190$tot.copies.g.soil.t0.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$tot.copies.g.soil.t0.obs, x=U.sens.T190$U, lwd=2, col="limegreen")
        points(y=U.sens.T190$light.copies.g.soil.t10.boot.median, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="dodgerblue")
        # points(y=U.sens.T190$light.copies.g.soil.t10.boot.median[inds], x=U.sens.T190$U[inds], pch=21, cex=0.6, col="black", bg="purple")
        lines(y=U.sens.T190$light.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2.5, col="black")
        lines(y=U.sens.T190$light.copies.g.soil.t10.obs, x=U.sens.T190$U, lwd=2, col="dodgerblue")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        par(xpd=NA)
        mtext(expression(paste("Abundance (16S copies g soil"^-1, ")", sep="")), side=2, line=2.9, cex=0.75)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        # legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("black","white","black","white","black","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2.5,0,2.5,0,2.5,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col=c("yellow","white","limegreen","white","dodgerblue","white"), pt.bg=c("yellow","white","limegreen","white","dodgerblue","white"), pch=c(NA,21,NA,21,NA,21), pt.cex=0, lwd=c(2,0,2,0,2,0), bty="o", cex=0.6, xjust=1, yjust=1)
        legend(x=1, y=y.max+(0.09*(y.max-y.min)), legend=c("total, time 10 (obs)", "total, time 10 (boot)", "total (unlabeled), time 0 (obs)", "total (unlabeled), time 0 (boot)", "unlabeled, time 10 (obs)", "unlabeled, time 10 (boot)"), col="black", pt.bg=c("yellow","tomato","limegreen","limegreen","dodgerblue","dodgerblue"), pch=c(NA,21,NA,21,NA,21), pt.cex=0.6,  bty="n", cex=0.6, xjust=1, yjust=1)
        par(xpd=FALSE)

      #Plots 3-12: histograms of observed molecular weights in 18O treatment at different values of U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      for (i in 1:length(selected.Us)){
        MW.boots <- as.numeric(U.sens.MW.T190[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5), 5:1004])
        hist(MW.boots, xlab="", ylab="", xaxt="n", yaxt="n", main="")
        abline(v=U.sens.MW.T190$MW.light[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, col="blue")
        abline(v=U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, col="red")
        rect(xleft=U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], ybottom=-5000, xright=5000, ytop=5000, border=NA, col=rgb(255, 0, 0, alpha=0.4*255, maxColorValue=255))
        # abline(v=U.sens.MW.T190$MW.obs.labeled[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)], lwd=1, lty=2, col="red")
        arrows(x0=quantile(MW.boots, probs=0.05, na.rm=TRUE), y0=0.125*max(hist(MW.boots, plot=FALSE)$counts), x1=quantile(MW.boots, probs=0.95, na.rm=TRUE), y1=0.125*max(hist(MW.boots, plot=FALSE)$counts), length=0, angle=90, code=3, col="limegreen", lwd=2.5)
        points(x=median(MW.boots, na.rm=TRUE), y=0.125*max(hist(MW.boots, plot=FALSE)$counts), pch=21, cex=0.7, col="black", bg="limegreen")
        MW.boots.remaining <- MW.boots[MW.boots < U.sens.MW.T190$MW.heavy[round(U.sens.MW.T190$U, 5) == round(selected.Us[i], 5)]]
        arrows(x0=quantile(MW.boots.remaining, probs=0.05, na.rm=TRUE), y0=0.25*max(hist(MW.boots, plot=FALSE)$counts), x1=quantile(MW.boots.remaining, probs=0.95, na.rm=TRUE), y1=0.25*max(hist(MW.boots, plot=FALSE)$counts), length=0, angle=90, code=3, col="purple", lwd=2.5)
        points(x=median(MW.boots.remaining, na.rm=TRUE), y=0.25*max(hist(MW.boots, plot=FALSE)$counts), pch=21, cex=0.7, col="black", bg="purple")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("MW (g mol"^-1, ")", sep="")), side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext("Frequency", side=2, line=2.4, cex=0.75)
        mtext(paste("U = ", format(selected.Us, digits=2)[i], sep=""), side=3, line=0, cex=0.75)
      }

      #Plot 13: bias in MW versus U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      y.min <- min(as.numeric(U.sens.MW.T190[1,5:1004]), na.rm=TRUE) - U.sens.MW.T190$MW.obs.labeled[1]
      y.max <- max(as.numeric(U.sens.MW.T190[(dim(U.sens.MW.T190)[1]),5:1004]), na.rm=TRUE) - U.sens.MW.T190$MW.obs.labeled[(dim(U.sens.MW.T190)[1])]
      plot(y=0, x=U.sens.MW.T190$U[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
      abline(v=0.327, lty=2, col="black")
      abline(h=0, col="black")
      for (i in 1:length(U.sens.MW.T190$U)){
        MW.boots <- as.numeric(U.sens.MW.T190[U.sens.MW.T190$U == U.sens.MW.T190$U[i], 5:1004])
        MW.boots.remaining <- MW.boots[MW.boots < U.sens.MW.T190$MW.heavy[U.sens.MW.T190$U == U.sens.MW.T190$U[i]]]
        MW.bias <- MW.boots.remaining - U.sens.MW.T190$MW.obs.labeled[U.sens.MW.T190$U == U.sens.MW.T190$U[i]]
        arrows(x0=U.sens.MW.T190$U[i], y0=quantile(MW.bias, probs=0.05, na.rm=TRUE), x1=U.sens.MW.T190$U[i], y1=quantile(MW.bias, probs=0.95, na.rm=TRUE), length=0, angle=90, code=3, col="purple", lwd=1.5)
        points(y=median(MW.bias,na.rm=TRUE), x=U.sens.MW.T190$U[i], pch=21, cex=0.6, col="black", bg="purple")
      }
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("Bias in molecular weight (g mol"^-1, ")", sep="")), side=2, line=2.4, cex=0.75)

      #Plot 14: bias in abundance of unlabeled copies at time 10 versus U
      par(mai=c(0.44,0.63,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      Q.L.10.bias <- U.sens.T190$light.copies.g.soil.t10.boot.median - U.sens.T190$light.copies.g.soil.t10.obs
      y.min <- min(Q.L.10.bias, na.rm=TRUE)
      y.max <- max(Q.L.10.bias, na.rm=TRUE)
      plot(y=Q.L.10.bias, x=U.sens.T190$U, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(0, 1), ylim=c(y.min, y.max))
        abline(v=0.327, lty=2, col="black")
        abline(h=0, col="black")
        points(y=Q.L.10.bias, x=U.sens.T190$U, pch=21, cex=0.6, col="black", bg="purple")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("Bias in abundance (16S copies g soil"^-1, ")", sep="")), side=2, line=2.4, cex=0.75)

      dev.off()
  #}










#Misc Troubleshooting:
  #Create a subset of the data containing only data for taxon 190:
    T190T1 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="16O",]
    T190T2 <- data.melted[data.melted$taxon==190 & data.melted$tmt=="18O",]
    T190T1
    T190T2

  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 190 along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T190T1.tube.out <- boot.TUBE.func(X=T190T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T190T2.tube.out <- boot.TUBE.func(X=T190T2, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T190T1.tube.out[4:9]
    T190T2.tube.out[4:9]

  #Create a subset of the data containing only data for taxon 190 in all tubes of the 'reference' treatments (i.e., '16O')
    T190ref <- data.melted[data.melted$taxon==190 & (data.melted$tmt=="16O"),]
    T190ref

  #Calculate the molecular weight, GC content, and average number of carbon and oxygen atoms per DNA nucleotide for taxon 190:
    T190ref.MW.out <- MW.calc(X=T190ref, vars=c("density.g.ml", "copies", "tube"))
    T190ref.MW.out

  #Calculate the intrinsic rate of increase (r, with bootstrapped estimates of uncertainty) for taxon 190 as determined by 18O incorporation
    T190T1v2.r.out <- boot.diff.r(X.light=T190T1, X.heavy=T190T2, X.reference=T190ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, CI=0.90, draws=1000)
    T190T1v2.r.out[2:6]

  #Create a subset of the data containing only data for taxon 190:
    T190T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="Time0",]
    T190T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="16O",]
    T190T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==190 & ncopies.tube.melted$tmt=="18O",]
    T190T0.tube
    T190T1.tube
    T190T2.tube

  #Calculate the bootstrapped (and observed) copies/uL for taxon 190 along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T190T0.tube.copies.out <- boot.TUBE.pop(X=T190T0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=100, CI=0.90, draws=1000)
    T190T12.tube.copies.out <- boot.TUBE.pop(X=rbind(T190T1.tube, T190T2.tube), M.soil=Sdat, vars=c("copies", "tube", "g.soil"), vol=50, CI=0.90, draws=1000)
    T190T0.tube.copies.out[4:9]
    T190T12.tube.copies.out[4:9]

    N.0 <- mean(T190T0.tube.copies.out$obs.N$tot.copies/T190T0.tube.copies.out$obs.N$g.soil)
    N.10 <- mean(T190T12.tube.copies.out$obs.N$tot.copies/T190T12.tube.copies.out$obs.N$g.soil)

    log(N.10 / N.0) * (1/10)

  
  










#Look at the rows of the output that contain at least one 'Inf' or '-Inf' value:
  all.comparisons.pop[apply((all.comparisons.pop[,5:14] == Inf | all.comparisons.pop[,5:14] == -Inf), 1, sum) > 0,] 
#Look at the rows of the output that contain at least one 'NA' value:
  all.comparisons.pop[apply(is.na(all.comparisons.pop[,5:14]), 1, sum) > 0,] 











