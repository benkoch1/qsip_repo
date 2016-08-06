# This code imports the TM qSIP data sets and performs the basic calculations on the data


graphics.off()	#close all graphics windows


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("qSIP_repo/sample.vec.R")                #sample.vec
  source("qSIP_repo/WAD.func.R")                  #WAD.func
  source("qSIP_repo/fit.norm.func.R")             #fit.norm.func
  source("qSIP_repo/boot.WAD.func.R")             #boot.WAD.func
  source("qSIP_repo/boot.WAD.paired.func.R")      #boot.WAD.paired.func
  source("qSIP_repo/diff.wad.calc.R")             #diff.wad.calc
  source("qSIP_repo/boot.diff.wad.R")             #boot.diff.wad
  source("qSIP_repo/MW.calc.R")                   #MW.calc
  source("qSIP_repo/MW.calc.Schildkraut.R")       #MW.calc.Schildkraut
  source("qSIP_repo/comparison.message.R")        #comparison.message
  source("qSIP_repo/ape.calc.R")                  #ape.calc
  source("qSIP_repo/boot.diff.ape.R")             #boot.diff.ape
  source("qSIP_repo/r.calc.R")                    #r.calc
  source("qSIP_repo/boot.diff.r.R")               #boot.diff.r
  source("qSIP_repo/boot.TUBE.func.R")            #boot.TUBE.func
  source("qSIP_repo/f.calc.R")                    #f.calc
  source("qSIP_repo/boot.diff.f.R")               #boot.diff.f
  source("qSIP_repo/all.taxa.calcs.R")            #all.taxa.calcs
  source("qSIP_repo/boot.pop.R")                  #boot.pop
  source("qSIP_repo/boot.TUBE.pop.R")             #boot.TUBE.pop
  source("qSIP_repo/comparison.message.pop.R")    #comparison.message.pop
  source("qSIP_repo/r.calc.pop.R")                #r.calc.pop
  source("qSIP_repo/f.calc.pop.R")                #f.calc.pop
  source("qSIP_repo/boot.r.pop.R")                #boot.r.pop
  source("qSIP_repo/boot.f.pop.R")                #boot.f.pop
  source("qSIP_repo/all.taxa.calcs.pop.R")        #all.taxa.calcs.pop
  source("qSIP_repo/WAD.by.taxon.func.R")         #WAD.by.taxon.func
  source("qSIP_repo/WAD.by.taxon.plot.R")         #WAD.by.taxon.plot


#Import raw data & save taxon names to create a dataframe of taxonomic codes and data:
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/TM_qSIP_data.txt", header=T, sep="\t", stringsAsFactors=T)
    taxa.names <- taxa.names.raw <- names(data)[12:ncol(data)]
  #Rename taxa columns; columns 12 and up are given a unique identifier code for taxon to match that in the to-be-created "taxa.id" data frame
    names(data)[12:ncol(data)] <- seq(1,ncol(data)-11)


##########{___________Quality screening of the data: identify & exclude density outliers_____________________________
  
  #Identify & exclude outlier density fractions that should be excluded because water mixed in with the CsCl at the light (top) end:
    par(mfrow=c(3,2))
    for (i in 1:length(levels(factor(as.character(data$rep))))){
      plot(x=data$density.g.ml[data$tmt == "16O" & data$rep == i], y=data$DNA.ng.ul[data$tmt == "16O" & data$rep == i], pch=21, bg="blue", col="black", xlab="density (g/ml)", ylab="[DNA] (ng/ul)", main=paste("rep ", i, sep=""))
      points(x=data$density.g.ml[data$tmt == "18O" & data$rep == i], y=data$DNA.ng.ul[data$tmt == "18O" & data$rep == i], pch=21, bg="red", col="black", cex=0.6)
      abline(v=1.65) 
    }
    par(mfrow=c(1,1))
    #View on a shorter axis as DNA concentration:
      par(mfrow=c(3,2))
      for (i in 1:length(levels(factor(as.character(data$rep))))){
        plot(x=data$density.g.ml[data$tmt == "16O" & data$rep == i], y=data$DNA.ng.ul[data$tmt == "16O" & data$rep == i], pch=21, bg="blue", col="black", xlim=c(1.575, max(data$density.g.ml, na.rm=TRUE)), xlab="density (g/ml)", ylab="[DNA] (ng/ul)", main=paste("rep ", i, sep=""))
        points(x=data$density.g.ml[data$tmt == "18O" & data$rep == i], y=data$DNA.ng.ul[data$tmt == "18O" & data$rep == i], pch=21, bg="red", col="black", cex=0.6)
        abline(v=1.65) 
      }
      par(mfrow=c(1,1))
    #View on a shorter axis as number of 16S copies:
      par(mfrow=c(3,2))
      for (i in 1:length(levels(factor(as.character(data$rep))))){
        plot(x=data$density.g.ml[data$tmt == "16O" & data$rep == i], y=data$qPCR.16S.copies.ul[data$tmt == "16O" & data$rep == i], pch=21, bg="blue", col="black", xlim=c(1.575, max(data$density.g.ml, na.rm=TRUE)), xlab="density (g/ml)", ylab="copies/ul", main=paste("rep ", i, sep=""))
        points(x=data$density.g.ml[data$tmt == "18O" & data$rep == i], y=data$qPCR.16S.copies.ul[data$tmt == "18O" & data$rep == i], pch=21, bg="red", col="black", cex=0.6)
        abline(v=1.65) 
      }
      par(mfrow=c(1,1))

      graphics.off()

    #Exclude fractions that are less than 1.65 g/ml:
      data <- data[data$density.g.ml >= 1.65,]

##########}__________________________________________________________________________________________________________


##########{___________Format data and create a dataframe containing taxonomic information____________________________
  
  #Add a column for the sum of proportional abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,12:ncol(data)])

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all 'true' taxa are included and they already sum to 1
  #According to Theresa's methods, OTUs were filtered to include only those ≥0.005% of total sequences.
  #The excluded OTUs can be considered erroneous and therefore it is proper to exclude them before calculating relative abundances, as was done in this case.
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

##########}__________________________________________________________________________________________________________


##########{___________Quality screening of the data: exclude replicates likely to have inadequate 16S data___________
      
  #Remove observations (fractions) where 16S copies were not measured:
    #First look at all the data and note that tube #14 did not have any unmeasured fractions:
    tapply(data.melted$copies, INDEX=list(data.melted$tube, data.melted$tmt), function(x) sum(is.na(x)))
    #Collect those fractions where 16S copies were not measured to assess the proportion of total DNA represented in those fractions
    data.melted.no.16S <- data.melted[is.na(data.melted$copies),]
    data.melted <- data.melted[!is.na(data.melted$copies),]
    #Proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data:
    #(so long as these proportions are low, there shouldn't be a problem estimating total 16S copies per tube based on the sum of fractions with 16S copies)
    #(Note again that tube #14 did not have any unmeasured fractions, therefore we need to create a row for this tube below)
    table(data.melted.no.16S$tube, data.melted.no.16S$tmt)
    prop.DNA.missing <- tapply(data.melted.no.16S$DNA.percent.tube, INDEX=list(data.melted.no.16S$tube, data.melted.no.16S$taxon), sum)
    prop.DNA.missing <- rbind(prop.DNA.missing[1:13,], rep(0, dim(prop.DNA.missing)[2]), prop.DNA.missing[14,])
    rownames(prop.DNA.missing)[14:15] <- c("14", "15")
    #Look at the proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data
    #remember, there is no taxon-level variation (because DNA is quantified in bulk); therefore look at the values per tube across all taxa:
    apply(prop.DNA.missing, 1, max)
    #For all tubes except 9 & 15 (18O-rep3 & 18O-rep5), there is less than 3% of total DNA in fractions that lack 16S data, indicating that for these tubes, the sum of 16S copies across all fractions should adequately represent tube-level 16S abundances
    #Tube 9 (18O-rep3) has 10% of total DNA in missing 16S fractions
    #Tube 15 (18O-rep5) has 24% of total DNA in missing 16S fractions
    #(Note that tubes 1,4,7,10,13 are the Time0 treatments and lack 16S copy data only because individual fractions were not sequenced)

##########}__________________________________________________________________________________________________________


#BASED ON THE ABOVE ANALYSIS, DROP TUBES 9 AND 15 (18O-REP3 & 18O-REP5) FROM FURTHER ANALYSIS:
  data.melted <- data.melted[!is.element(data.melted$tube, c(9,15)),]
  #(reorder data frame by taxon, tube (rep & treatment), and fraction)
  data.melted <- data.melted[order(data.melted$taxon, data.melted$tube, data.melted$fraction),]
  rownames(data.melted) <- 1:dim(data.melted)[1]


#Import soil extraction data & calculate mass of soil represented by the DNA in each tube:
  Sdat <- read.table("qSIP_data/TM_SoilExtractionData.txt", header=TRUE, sep="\t")
  #Assign tube numbers in same way as was done above for full data set:
  tube.key <- gsub(pattern="(.*)\\-(\\d+)", replacement="\\2\\.\\1", x=Sdat$sample, perl=TRUE)
  Sdat$tube <- as.numeric(factor(tube.key))
  Sdat$g.soil <- (Sdat$mean.qubit.ng.ul * Sdat$ul.used.to.make.800.ng) * (1/Sdat$total.ng.DNA) * (Sdat$g.soil.extracted)
  Sdat$g.soil - Sdat$g.soil.tube
  summary(Sdat)
  Sdat


#Import Time0 data & save taxon names to check that they are the same as in the full dataset:
  #NOTE: treatment code names cannot contain spaces
    data.T0 <- read.table("qSIP_data/TM_qSIP_T0_Data_redo.txt", header=T, sep="\t", stringsAsFactors=T, colClasses=c("numeric","factor",rep("numeric",367)))
    taxa.names.T0 <- names(data.T0)[6:ncol(data.T0)]
  #Check that taxa names in T0 dataset are the same as those in the full (raw) dataset:
    taxa.names.raw == taxa.names.T0
    sum(taxa.names.raw != taxa.names.T0)
  #They are the same.
  
  
##########{___________Format Time0 data______________________________________________________________________________
  
  #Rename taxa columns as was done for full dataset; columns 6 and up are given a unique identifier code for taxon to match that in the "taxa.id" data frame
    names(data.T0)[6:ncol(data.T0)] <- seq(1,ncol(data.T0)-5)

  #Add a column for the sum of proportional abundance of all taxa by fraction
    data.T0$sum.abundance <- apply(data.T0[,6:dim(data.T0)[2]], 1, sum)

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all 'true' taxa are included and they already sum to 1
  #According to Theresa's methods, OTUs were filtered to include only those ≥0.005% of total sequences.
  #The excluded OTUs can be considered erroneous and therefore it is proper to exclude them before calculating relative abundances, as was done in this case.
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

##########}__________________________________________________________________________________________________________


##########{___________Calculate tube-level abundance of 16S genes for all replicates_________________________________
  
#Create a tube-level 16S dataset by adding analagous tube-level data from the fraction-based dataset to the Time0 data set (assume tube = sum of fractions; see the check on this assumption above):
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

##########}__________________________________________________________________________________________________________


#BASED ON THE ABOVE ANALYSIS, DROP TUBES 9 AND 15 (18O-REP3 & 18O-REP5) FROM FURTHER POPULATION-LEVEL ANALYSIS:
  ncopies.tube.melted <- ncopies.tube.melted[!is.element(ncopies.tube.melted$tube, c(9,15)),]
  #(reorder data frame by taxon and tube (rep & treatment))
  ncopies.tube.melted <- ncopies.tube.melted[order(ncopies.tube.melted$taxon, ncopies.tube.melted$tube),]
  rownames(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]


##########{___________Filter out rare taxa that do not occur in a sufficient number of replicates____________________

#Filter the data so that only taxa with an appropriate level of occurrence and replication among the tubes and treatments of the experiment are retained for further analysis:
  #{
  #First back up the complete data frames:
    data.melted.all <- data.melted
    ncopies.tube.melted.all <- ncopies.tube.melted


  #Keep only those taxa that occurred in all (or nearly all) tubes of the experiment:
    #Because two tubes of the 18O treatment were already removed from analysis, do the filtering like this (2 STEPS):
    #To remain in the analysis, a taxon must occur in all three remaining 18O tubes.
    #That taxon must also occur in at least 8 of the 10 remaining tubes from the 16O and Time zero treatment.
  
    #First, we'll determine which taxa meet those criteria, using the 'ncopies.tube.melted' data frame, 
    #because it contains tube-level taxon abundances across all treatments (Time 0 included)
    #then, we'll also keep only those same taxa in the 'data.melted' data frame, which only has data for the two isotope treatments (16O and 18O)

    #EXPLORATORY (This would be a simplified filtering strategy that does not adequately account for the need to maintain sufficeint replication across all treatments):
      #Subset the melted tube-level abundance data into only those taxon-tubes with copies present:
      ncopies.tube.melted.occurrences <- ncopies.tube.melted[ncopies.tube.melted$copies > 0,]
          #Convert the factor columns to factor:
            ncopies.tube.melted.occurrences$taxon <- factor(ncopies.tube.melted.occurrences$taxon)
            ncopies.tube.melted.occurrences$kingdom <- factor(ncopies.tube.melted.occurrences$kingdom)
            ncopies.tube.melted.occurrences$phylum <- factor(ncopies.tube.melted.occurrences$phylum)
            ncopies.tube.melted.occurrences$class <- factor(ncopies.tube.melted.occurrences$class)
            ncopies.tube.melted.occurrences$order <- factor(ncopies.tube.melted.occurrences$order)
            ncopies.tube.melted.occurrences$family <- factor(ncopies.tube.melted.occurrences$family)
            ncopies.tube.melted.occurrences$genus <- factor(ncopies.tube.melted.occurrences$genus)
        dim(ncopies.tube.melted)
        dim(ncopies.tube.melted.occurrences)

      #Create a function to pass to tapply for calculating the number of unique tubes having copies for each taxon:
        length.unique <- function(X){
          length(unique(X))
        }

      #Calculate the number of unique tubes with copies present for each taxon:
        tubes.per.taxon <- tapply(ncopies.tube.melted.occurrences$tube, ncopies.tube.melted.occurrences$taxon, length.unique)
        tubes.per.taxon <- sort(tubes.per.taxon)

      #Consider keeping only those taxa that occur in at least 11 of the 13 remaining tubes of the experiment:
        dev.off()
        dev.new(width=3.5, height=7)
        par(mfrow=c(2,1))
        hist(tubes.per.taxon, xlab="# of tubes per taxon", ylab="# of taxa", main="")
        abline(v=10.5, col="red")
        plot(x=1:length(tubes.per.taxon), y=as.numeric(tubes.per.taxon), xlab="taxon (sorted by # tubes per taxon)", ylab="# of tubes per taxon", type="l")
        abline(h=10.5, col="red")
        par(mfrow=c(1,1))
        length(tubes.per.taxon)   #total number of taxa
        # tubes.per.taxon[as.numeric(tubes.per.taxon) >= 11]
        length(tubes.per.taxon[as.numeric(tubes.per.taxon) >= 11])   #number of taxa that occurred in at least 11 of the 13 remaining tubes

        dev.off()


    #That's all groovy above, but since we already excluded two tubes [TUBES 9 AND 15 (18O-REP3 & 18O-REP5) -- SEE ABOVE] from the analysis, we need a modified filtering strategy:

    #STEP 1:
      #Therefore, subset the data into only those taxon-tubes with copies present in the 18O treatment (which is the treatment lacking all 5 reps):
      ncopies.tube.melted.occurrences.18O <- ncopies.tube.melted[ncopies.tube.melted$copies > 0 & ncopies.tube.melted$tmt == "18O",]
          #Convert the factor columns to factor:
            ncopies.tube.melted.occurrences.18O$taxon <- factor(ncopies.tube.melted.occurrences.18O$taxon)
            ncopies.tube.melted.occurrences.18O$kingdom <- factor(ncopies.tube.melted.occurrences.18O$kingdom)
            ncopies.tube.melted.occurrences.18O$phylum <- factor(ncopies.tube.melted.occurrences.18O$phylum)
            ncopies.tube.melted.occurrences.18O$class <- factor(ncopies.tube.melted.occurrences.18O$class)
            ncopies.tube.melted.occurrences.18O$order <- factor(ncopies.tube.melted.occurrences.18O$order)
            ncopies.tube.melted.occurrences.18O$family <- factor(ncopies.tube.melted.occurrences.18O$family)
            ncopies.tube.melted.occurrences.18O$genus <- factor(ncopies.tube.melted.occurrences.18O$genus)
        dim(ncopies.tube.melted)
        dim(ncopies.tube.melted.occurrences.18O)

      #Calculate the number of unique tubes in the 18O treatment with copies present for each taxon:
        tubes.per.taxon.18O <- tapply(ncopies.tube.melted.occurrences.18O$tube, ncopies.tube.melted.occurrences.18O$taxon, length.unique)
        tubes.per.taxon.18O <- sort(tubes.per.taxon.18O)
  
      #Keep only those taxa that occur in all three of the 3 remaining tubes of the 18O treatment:
        dev.off()
        dev.new(width=3.5, height=7)
        par(mfrow=c(2,1))
        hist(tubes.per.taxon.18O, xlab="# of tubes per taxon", ylab="# of taxa", main="")
        abline(v=2.75, col="red")
        plot(x=1:length(tubes.per.taxon.18O), y=as.numeric(tubes.per.taxon.18O), xlab="taxon (sorted by # tubes per taxon)", ylab="# of tubes per taxon", type="l")
        abline(h=2.75, col="red")
        par(mfrow=c(1,1))
        length(tubes.per.taxon.18O)   #total number of taxa occuring in the 18O treatment (after removing 2 'bad' tubes above)
        # tubes.per.taxon.18O[as.numeric(tubes.per.taxon.18O) >= 3]
        length(tubes.per.taxon.18O[as.numeric(tubes.per.taxon.18O) >= 3])   #number of taxa that occurred in all 3 of the 3 remaining tubes of the 18O treatment

        dev.off()

      #Now, subset the ncopies.tube.melted dataframe FOR REAL so that it only contains taxon-tubes for taxa occurring in all 3 of the remaining 18O reps:
        ncopies.tube.melted <- ncopies.tube.melted[ncopies.tube.melted$taxon %in% names(tubes.per.taxon.18O[as.numeric(tubes.per.taxon.18O) >= 3]),]
        row.names(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]
          #Re-convert the factor columns to factor:
            ncopies.tube.melted$taxon <- factor(ncopies.tube.melted$taxon)
            ncopies.tube.melted$kingdom <- factor(ncopies.tube.melted$kingdom)
            ncopies.tube.melted$phylum <- factor(ncopies.tube.melted$phylum)
            ncopies.tube.melted$class <- factor(ncopies.tube.melted$class)
            ncopies.tube.melted$order <- factor(ncopies.tube.melted$order)
            ncopies.tube.melted$family <- factor(ncopies.tube.melted$family)
            ncopies.tube.melted$genus <- factor(ncopies.tube.melted$genus)
        dim(ncopies.tube.melted.all)
        dim(ncopies.tube.melted)

    #STEP 2:
      #Next, subset the step-1 filtered data above into only those taxon-tubes with copies present in the other two treatments (Time 0 and 18O):
      ncopies.tube.melted.occurrences.not18O <- ncopies.tube.melted[ncopies.tube.melted$copies > 0 & ncopies.tube.melted$tmt != "18O",]
          #Convert the factor columns to factor:
            ncopies.tube.melted.occurrences.not18O$taxon <- factor(ncopies.tube.melted.occurrences.not18O$taxon)
            ncopies.tube.melted.occurrences.not18O$kingdom <- factor(ncopies.tube.melted.occurrences.not18O$kingdom)
            ncopies.tube.melted.occurrences.not18O$phylum <- factor(ncopies.tube.melted.occurrences.not18O$phylum)
            ncopies.tube.melted.occurrences.not18O$class <- factor(ncopies.tube.melted.occurrences.not18O$class)
            ncopies.tube.melted.occurrences.not18O$order <- factor(ncopies.tube.melted.occurrences.not18O$order)
            ncopies.tube.melted.occurrences.not18O$family <- factor(ncopies.tube.melted.occurrences.not18O$family)
            ncopies.tube.melted.occurrences.not18O$genus <- factor(ncopies.tube.melted.occurrences.not18O$genus)
        dim(ncopies.tube.melted.all)
        dim(ncopies.tube.melted)
        dim(ncopies.tube.melted.occurrences.not18O)

      #Calculate the number of unique tubes in the non-18O treatments (i.e., Time 0 and 16O) with copies present for each taxon:
        tubes.per.taxon.not18O <- tapply(ncopies.tube.melted.occurrences.not18O$tube, ncopies.tube.melted.occurrences.not18O$taxon, length.unique)
        tubes.per.taxon.not18O <- sort(tubes.per.taxon.not18O)

      #Keep only those taxa that occur in at least 8 of the 10 non-18O tubes of the experiment:
        dev.off()
        dev.new(width=3.5, height=7)
        par(mfrow=c(2,1))
        hist(tubes.per.taxon.not18O, xlab="# of tubes per taxon", ylab="# of taxa", main="")
        abline(v=7.5, col="red")
        plot(x=1:length(tubes.per.taxon.not18O), y=as.numeric(tubes.per.taxon.not18O), xlab="taxon (sorted by # tubes per taxon)", ylab="# of tubes per taxon", type="l")
        abline(h=7.5, col="red")
        par(mfrow=c(1,1))
        length(tubes.per.taxon.not18O)   #total number of taxa occuring in the combined 16O & Time0 treatments
        # tubes.per.taxon.not18O[as.numeric(tubes.per.taxon.not18O) >= 8]
        length(tubes.per.taxon.not18O[as.numeric(tubes.per.taxon.not18O) >= 8])   #number of taxa that occurred in at least 8 of the 10 tubes from the combined 16O & Time0 treatments

        dev.off()

      #Now, subset the ncopies.tube.melted dataframe FOR REAL AGAIN so that it only contains taxon-tubes for taxa occurring in at least 8 of the 10 non-18O tubes of the experiment:
      #(This is in addition to the STEP 1 filtering step above, which kept only taxa that occurred in all 3 of the remaining 18O reps)
        ncopies.tube.melted <- ncopies.tube.melted[ncopies.tube.melted$taxon %in% names(tubes.per.taxon.not18O[as.numeric(tubes.per.taxon.not18O) >= 8]),]
        row.names(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]
          #Re-convert the factor columns to factor:
            ncopies.tube.melted$taxon <- factor(ncopies.tube.melted$taxon)
            ncopies.tube.melted$kingdom <- factor(ncopies.tube.melted$kingdom)
            ncopies.tube.melted$phylum <- factor(ncopies.tube.melted$phylum)
            ncopies.tube.melted$class <- factor(ncopies.tube.melted$class)
            ncopies.tube.melted$order <- factor(ncopies.tube.melted$order)
            ncopies.tube.melted$family <- factor(ncopies.tube.melted$family)
            ncopies.tube.melted$genus <- factor(ncopies.tube.melted$genus)
        dim(ncopies.tube.melted.all)
        dim(ncopies.tube.melted)
        length(levels(ncopies.tube.melted.all$taxon))
        length(levels(ncopies.tube.melted$taxon))
        #Taxa excluded according to the filtering steps above:
        length(levels(ncopies.tube.melted.all$taxon)[!is.element(levels(ncopies.tube.melted.all$taxon), levels(ncopies.tube.melted$taxon))])        
        levels(ncopies.tube.melted.all$taxon)[!is.element(levels(ncopies.tube.melted.all$taxon), levels(ncopies.tube.melted$taxon))]


    #Filter the 'data.melted' qSIP data frame in the same way as was done above for the 'ncopies.tube.melted' dataframe so that they both contain the same set of taxa:
      data.melted  <- data.melted[data.melted$taxon %in% levels(ncopies.tube.melted$taxon),]
      row.names(data.melted) <- 1:dim(data.melted)[1]
        #Re-convert the factor columns to factor:
          data.melted$taxon <- factor(data.melted$taxon)
          data.melted$kingdom <- factor(data.melted$kingdom)
          data.melted$phylum <- factor(data.melted$phylum)
          data.melted$class <- factor(data.melted$class)
          data.melted$order <- factor(data.melted$order)
          data.melted$family <- factor(data.melted$family)
          data.melted$genus <- factor(data.melted$genus)
      dim(data.melted.all)
      dim(data.melted)
      length(levels(data.melted.all$taxon))
      length(levels(data.melted$taxon))
      #Taxa excluded according to the filtering steps above:
      length(levels(data.melted.all$taxon)[!is.element(levels(data.melted.all$taxon), levels(data.melted$taxon))])        
      levels(data.melted.all$taxon)[!is.element(levels(data.melted.all$taxon), levels(data.melted$taxon))]
    

    #Calculate the proportion of sequence reads excluded (after any filtering that was done in qiime & after exclusion of outlier density fractions) when the threshold 
      # for inclusion of a taxon is set such that it must occur according to the criteria above:
      #First, calculate the sum of all relative abundances of all taxa prior to filtering:
        #Do this for the 16O and 18O data (but remember to exclude tubes 9 & 15 (18O-rep3 & 18O-rep5)):
          taxa.rel.abundance <- apply(data[!(data$tmt == "18O" & is.element(data$rep, c(3,5))), 12:(dim(data)[2]-1)], 2, sum, na.rm=TRUE)
          sum(as.numeric(taxa.rel.abundance)) == sum(data[!(data$tmt == "18O" & is.element(data$rep, c(3,5))), 12:(dim(data)[2]-1)], na.rm=TRUE)
          tot.rel.abundance <- sum(as.numeric(taxa.rel.abundance))
          tot.rel.abundance
        #Do this for the Time 0 data (excluding tubes 9 & 15 (18O-rep3 & 18O-rep5) is uneccesary since they do not occur in this data frame):
          T0.taxa.rel.abundance <- apply(data.T0[,6:(dim(data.T0)[2]-1)], 2, sum, na.rm=TRUE)
          sum(as.numeric(T0.taxa.rel.abundance)) == sum(data.T0[,6:(dim(data.T0)[2]-1)], na.rm=TRUE)
          T0.tot.rel.abundance <- sum(as.numeric(T0.taxa.rel.abundance))
          T0.tot.rel.abundance
        #Sum the two to get total overall relative abundance across all treatments (16O, 18O, Time 0):
          ALL.tot.rel.abundance <- tot.rel.abundance + T0.tot.rel.abundance
          ALL.tot.rel.abundance
      #Next, calculate the sum of all relative abundances of all taxa that remain after filtering:
        #Do this for the 16O and 18O data (but remember to exclude tubes 9 & 15 (18O-rep3 & 18O-rep5)):
          data.rel.abundance.filtered <- data[!(data$tmt == "18O" & is.element(data$rep, c(3,5))), names(data)[names(data) %in% levels(ncopies.tube.melted$taxon)]]
          sum(data.rel.abundance.filtered, na.rm=TRUE)
        #Do this for the Time 0 data (excluding tubes 9 & 15 (18O-rep3 & 18O-rep5) is uneccesary since they do not occur in this data frame):
          data.T0.rel.abundance.filtered <- data.T0[, names(data.T0)[names(data.T0) %in% levels(ncopies.tube.melted$taxon)]]
          sum(data.T0.rel.abundance.filtered, na.rm=TRUE)
      #Excluded reads are Y proportion of total reads:
        (ALL.tot.rel.abundance - (sum(data.rel.abundance.filtered, na.rm=TRUE) + sum(data.T0.rel.abundance.filtered, na.rm=TRUE))) / ALL.tot.rel.abundance
      #Included reads are Y proportion of total reads:
        (sum(data.rel.abundance.filtered, na.rm=TRUE) + sum(data.T0.rel.abundance.filtered, na.rm=TRUE)) / ALL.tot.rel.abundance
        #~99% of reads are kept using this filtering approach (after any filtering that was done in qiime & after exclusion of outlier density fractions)
  #}

##########}__________________________________________________________________________________________________________


#Import data frame containing the treatment comparisons to perform:
  Tcompare <- read.table("qSIP_data/TM_TreatmentComparisons.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","character","character","character","numeric","character"))
  summary(Tcompare)
  Tcompare


#Import data frame containing the Time 0 treatment comparisons to perform:
  TcompareTime0 <- read.table("qSIP_data/TM_TreatmentComparisons_Time0.txt", header=TRUE, sep="\t", colClasses=c("factor","character","character","numeric","character"))
  summary(TcompareTime0)
  TcompareTime0




################ Create a test data set for paired calcs that is realtively small ################
#Note that 'rep' serves as the 'pairing' variable linking paired tubes across treatments

#Define the top 20 taxa in terms of total copies in the entire dataset:
  summary(data.melted)
  tot.taxa.copies <- data.frame(taxon=names(tapply(data.melted$copies, data.melted$taxon, sum)), tot.copies=as.numeric(tapply(data.melted$copies, data.melted$taxon, sum)))
  tot.taxa.copies <- tot.taxa.copies[order(tot.taxa.copies$tot.copies, decreasing=TRUE),]
  row.names(tot.taxa.copies) <- 1:dim(tot.taxa.copies)[1]
  tot.taxa.copies
  taxon.subset <- as.character(tot.taxa.copies$taxon[1:20])
  taxon.subset

#Subset the data to include only those 20 taxa:
  data.melted.subset <- data.melted[data.melted$taxon %in% taxon.subset,]
  #Convert the factor columns to factor:
    data.melted.subset$taxon <- factor(data.melted.subset$taxon)
    data.melted.subset$tmt <- factor(data.melted.subset$tmt)
    data.melted.subset$sample <- factor(data.melted.subset$sample)
    data.melted.subset$kingdom <- factor(data.melted.subset$kingdom)
    data.melted.subset$phylum <- factor(data.melted.subset$phylum)
    data.melted.subset$class <- factor(data.melted.subset$class)
    data.melted.subset$order <- factor(data.melted.subset$order)
    data.melted.subset$family <- factor(data.melted.subset$family)
    data.melted.subset$genus <- factor(data.melted.subset$genus)
  #Fix row names:
    row.names(data.melted.subset) <- 1:dim(data.melted.subset)[1]

  summary(data.melted.subset)
  dim(data.melted.subset)
  dim(data.melted)


#Subset the Time0 data (copies) to include only those 20 taxa:
  ncopies.tube.melted.subset <- ncopies.tube.melted[ncopies.tube.melted$taxon %in% taxon.subset,]
  #Convert the factor columns to factor:
    ncopies.tube.melted.subset$taxon <- factor(ncopies.tube.melted.subset$taxon)
    ncopies.tube.melted.subset$tmt <- factor(ncopies.tube.melted.subset$tmt)
    ncopies.tube.melted.subset$kingdom <- factor(ncopies.tube.melted.subset$kingdom)
    ncopies.tube.melted.subset$phylum <- factor(ncopies.tube.melted.subset$phylum)
    ncopies.tube.melted.subset$class <- factor(ncopies.tube.melted.subset$class)
    ncopies.tube.melted.subset$order <- factor(ncopies.tube.melted.subset$order)
    ncopies.tube.melted.subset$family <- factor(ncopies.tube.melted.subset$family)
    ncopies.tube.melted.subset$genus <- factor(ncopies.tube.melted.subset$genus)
  #Fix row names:
    row.names(ncopies.tube.melted.subset) <- 1:dim(ncopies.tube.melted.subset)[1]

  summary(ncopies.tube.melted.subset)
  dim(ncopies.tube.melted.subset)
  dim(data.melted)


  # fix subsetting above to include all fractions...even those with zero copies for taxon x? -- MAY not be necessary
  # add 'paired' variable to data frames
  # how would I do this bootstrapping from scratch (i.e., not within existing functions)?
  # then build it in.


  levels(factor(as.character(data.melted.subset$rep)))
  data1 <- data.melted.subset[data.melted.subset$tmt == "16O",]
  data2 <- data.melted.subset[data.melted.subset$tmt == "18O",]

  #Convert the factor columns to factor:
    data1$taxon <- factor(data1$taxon)
    data1$tmt <- factor(data1$tmt)
    data1$sample <- factor(data1$sample)
    data1$kingdom <- factor(data1$kingdom)
    data1$phylum <- factor(data1$phylum)
    data1$class <- factor(data1$class)
    data1$order <- factor(data1$order)
    data1$family <- factor(data1$family)
    data1$genus <- factor(data1$genus)
  #Convert the factor columns to factor:
    data2$taxon <- factor(data2$taxon)
    data2$tmt <- factor(data2$tmt)
    data2$sample <- factor(data2$sample)
    data2$kingdom <- factor(data2$kingdom)
    data2$phylum <- factor(data2$phylum)
    data2$class <- factor(data2$class)
    data2$order <- factor(data2$order)
    data2$family <- factor(data2$family)
    data2$genus <- factor(data2$genus)

  #Get the levels of the pairs for each group:
  levels(factor(as.character(data1$rep)))
  levels(factor(as.character(data2$rep)))

  # #Get the levels of the pairs for each group and put them in order:
  # levels.g1 <- levels(factor(as.character(data1$rep)))[order(levels(factor(as.character(data1$rep))))]
  # levels.g2 <- levels(factor(as.character(data2$rep)))[order(levels(factor(as.character(data2$rep))))]
  #
  # #Test that the levels are identical between the groups:
  # if (length(levels.g1) != length(levels.g2)){
  #   stop("treatments 1 & 2 contain some unpaired replicates")
  # } else if (sum(levels.g1 != levels.g2) > 0){
  #   stop("treatments 1 & 2 contain some unpaired replicates")
  # }

  #Do the calculations for one taxon:
  data3 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "16O",]
  #data3 has more reps than data4; therefore keep only the paired reps:
  data3 <- data3[data3$rep %in% c(1,2,4),]
  data4 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "18O",]

  #Convert the factor columns to factor:
    data3$taxon <- factor(data3$taxon)
    data3$tmt <- factor(data3$tmt)
    data3$sample <- factor(data3$sample)
    data3$kingdom <- factor(data3$kingdom)
    data3$phylum <- factor(data3$phylum)
    data3$class <- factor(data3$class)
    data3$order <- factor(data3$order)
    data3$family <- factor(data3$family)
    data3$genus <- factor(data3$genus)
  #Convert the factor columns to factor:
    data4$taxon <- factor(data4$taxon)
    data4$tmt <- factor(data4$tmt)
    data4$sample <- factor(data4$sample)
    data4$kingdom <- factor(data4$kingdom)
    data4$phylum <- factor(data4$phylum)
    data4$class <- factor(data4$class)
    data4$order <- factor(data4$order)
    data4$family <- factor(data4$family)
    data4$genus <- factor(data4$genus)

  # #Get the levels of the pairs for each group and put them in order:
  # levels.g1 <- levels(factor(as.character(data3$rep)))[order(levels(factor(as.character(data3$rep))))]
  # levels.g2 <- levels(factor(as.character(data4$rep)))[order(levels(factor(as.character(data4$rep))))]
  #
  # #Test that the levels are identical between the groups:
  # if (length(levels.g1) != length(levels.g2)){
  #   stop("treatments 1 & 2 contain some unpaired replicates")
  # } else if (sum(levels.g1 != levels.g2) > 0){
  #   stop("treatments 1 & 2 contain some unpaired replicates")
  # }




  # X1 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "16O",]
  # X1 <- X1[X1$rep %in% c(1,2,4),]
  # X2 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "18O",]
  # vars=c("density.g.ml", "copies", "tube", "rep")
  # CI=0.90
  # draws=20
  # size=NULL

  #Do a similar function for boot.TUBE.func (& boot.TUBE.pop) (and check which functions call these)
  #Build in options to boot.diff.ape, boot.diff.r, boot.diff.f, boot.diff.wad
  #Deal with U.sens.func, all.taxa.calcs, all.taxa.calcs.pop
  #Also do all this for boot.TUBE.pop, boot.pop, boot.r.pop, boot.f.pop?
  boot.WAD.paired.func <- function(X1, X2, vars=c("density.g.ml", "copies", "tube", "pair"), CI=0.90, draws=1000, size=NULL){

    # Create dataframes of only x, y, rep, and pair: 
     data1 <- data.frame(x=X1[,vars[1]], y=X1[,vars[2]], rep=factor(X1[,vars[3]]), pair=factor(as.character(X1[,vars[4]])))
     data2 <- data.frame(x=X2[,vars[1]], y=X2[,vars[2]], rep=factor(X2[,vars[3]]), pair=factor(as.character(X2[,vars[4]])))

    # Get the levels of the pairs for each group and put them in order:
     levels.g1 <- levels(factor(as.character(data1$pair)))[order(levels(factor(as.character(data1$pair))))]
     levels.g2 <- levels(factor(as.character(data2$pair)))[order(levels(factor(as.character(data2$pair))))]

    # Test that the levels are identical between the groups:
     if (length(levels.g1) != length(levels.g2)){
       stop("treatments 1 & 2 contain some unpaired replicates")
     } else if (sum(levels.g1 != levels.g2) > 0){
       stop("treatments 1 & 2 contain some unpaired replicates")
     }

    # Test that the number of reps equals the number of pairs within each group:
     if (length(levels(data1$rep)) != length(levels(data1$pair)) | length(levels(data2$rep)) != length(levels(data2$pair))){
       stop("number of replicates does not match number of pairs in treatment 1 and/or treatment 2")
     }

    # Calculate observed weighted average density (WAD) for each rep:
     #Treatment 1:
     obs.wads1 <- data.frame(matrix(nrow=length(levels(data1$rep)), ncol=2))
     names(obs.wads1) <- c("wad", "rep")
     for (r in 1:length(levels(data1$rep))){
       obs.wads1$rep[r] <- levels(data1$rep)[r]
       obs.wads1$wad[r] <- WAD.func(y=data1$y[data1$rep == levels(data1$rep)[r]], x=data1$x[data1$rep == levels(data1$rep)[r]])
        }
      obs.wads1$rep <- factor(obs.wads1$rep)

     #Treatment 2:
     obs.wads2 <- data.frame(matrix(nrow=length(levels(data2$rep)), ncol=2))
     names(obs.wads2) <- c("wad", "rep")
     for (r in 1:length(levels(data2$rep))){
       obs.wads2$rep[r] <- levels(data2$rep)[r]
       obs.wads2$wad[r] <- WAD.func(y=data2$y[data2$rep == levels(data2$rep)[r]], x=data2$x[data2$rep == levels(data2$rep)[r]])
        }
      obs.wads2$rep <- factor(obs.wads2$rep)

    # Paired Bootstrapping: Calculate a bootstrap vector of mean WADs across reps in exactly the same way for each treatment group:
     if (is.null(size)){
       size <- dim(obs.wads1)[1]
     }
     boot.wads1 <- boot.wads2 <- numeric()
     for (i in 1:draws){
       indices <- sample.vec(1:dim(obs.wads1)[1], size, replace=TRUE)
       boot.wads1[i] <- mean(obs.wads1$wad[indices], na.rm=T)
       boot.wads2[i] <- mean(obs.wads2$wad[indices], na.rm=T)
     }
     boot.wads.CI1 <- quantile(boot.wads1, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
     boot.wads.CI2 <- quantile(boot.wads2, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
     reps.NAs1 <- obs.wads1$rep[is.na(obs.wads1$wad)]
     if (length(reps.NAs1) == 0){
       message1 <- "none"
     } else  message1 <- paste("Warning: no occurrences in rep ", paste(reps.NAs1, collapse=" & "), sep="")
     reps.NAs2 <- obs.wads2$rep[is.na(obs.wads2$wad)]
     if (length(reps.NAs2) == 0){
       message2 <- "none"
     } else  message2 <- paste("Warning: no occurrences in rep ", paste(reps.NAs2, collapse=" & "), sep="")

    # Return results as a list of lists:
     boot.out1 <- list(boot.wads=boot.wads1, obs.wads=obs.wads1, obs.wad.mean=mean(obs.wads1$wad, na.rm=T), boot.wads.mean=mean(boot.wads1, na.rm=T), boot.wads.median=median(boot.wads1, na.rm=T), boot.wads.CI=boot.wads.CI1, message=message1)
     boot.out2 <- list(boot.wads=boot.wads2, obs.wads=obs.wads2, obs.wad.mean=mean(obs.wads2$wad, na.rm=T), boot.wads.mean=mean(boot.wads2, na.rm=T), boot.wads.median=median(boot.wads2, na.rm=T), boot.wads.CI=boot.wads.CI2, message=message2)

  return(list(boot.out1=boot.out1, boot.out2=boot.out2))

  }



  test1 <- boot.WAD.paired.func(X1=data1, X2=data2, vars=c("density.g.ml", "copies", "tube", "rep"), CI=0.90, draws=1000, size=NULL)
  test1

  test2 <- boot.WAD.paired.func(X1=data3, X2=data4, vars=c("density.g.ml", "copies", "tube", "rep"), CI=0.90, draws=1000, size=NULL)
  test2

  test3 <- boot.WAD.func(X=data3, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000, size=NULL)
  test3

  test4 <- boot.WAD.func(X=data4, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000, size=NULL)
  test4





  X1 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "16O",]
  X1 <- X1[X1$rep %in% c(1,2,4),]
  X2 <- data.melted.subset[data.melted.subset$taxon == "1" & data.melted.subset$tmt == "18O",]
  vars=c("density.g.ml", "copies", "tube", "tmt")
  pair.var="rep"
  CI=0.90
  draws=20
  tailed.test=2


  boot.diff.wad <- function(X1, X2, vars=c("density.g.ml", "copies", "tube", "trt.code"), pair.var=NULL, CI=0.90, draws=1000, tailed.test=2){
    if (is.null(pair.var)){
      group1 <- boot.WAD.func(X=X1, vars=vars[1:3], CI=CI, draws=draws)
      group2 <- boot.WAD.func(X=X2, vars=vars[1:3], CI=CI, draws=draws)
    }
    if (!is.null(pair.var)){
      groups12 <- boot.WAD.paired.func(X1=X1, X2=X2, vars=c(vars[1:3], pair.var), CI=CI, draws=draws)
      group1 <- groups12$boot.out1
      group2 <- groups12$boot.out2
    }

     diff.wad.out <- diff.wad.calc(X1=X1, X2=X2, boot.out1=group1, boot.out2=group2, var=vars[4], CI=CI, draws=draws, tailed.test=tailed.test)
     diff.wad.out
   }


  test5 <- boot.diff.wad(X1=data1, X2=data2, vars=c("density.g.ml", "copies", "tube", "tmt"), pair.var="rep", CI=0.90, draws=1000, tailed.test=2)
  test5

  test6 <- boot.diff.wad(X1=data3, X2=data4, vars=c("density.g.ml", "copies", "tube", "tmt"), pair.var="rep", CI=0.90, draws=1000, tailed.test=2)
  test6












##########{___________Some examples of how to use the qSIP functions_________________________________________________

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
    T104T1v2.r.out <- boot.diff.r(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.33, v.frac=50, CI=0.90, draws=1000)
    T104T1v2.r.out
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T104T1.tube.out <- boot.TUBE.func(X=T104T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T104T1.tube.out
  #Calculate the flux of carbon into biomass (with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.f.out <- boot.diff.f(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.33, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T104T1v2.f.out
  #Note that the 'message' in the output of most of the functions warns if a taxon was not detected in a tube(s) (as was the case for taxon 341):
    T341T1 <- data.melted[data.melted$taxon==341 & data.melted$tmt=="16O",]
    T341T1.boot.out <- boot.WAD.func(X=T341T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T341T1.boot.out
    T341T2 <- data.melted[data.melted$taxon==341 & data.melted$tmt=="18O",]
    T341T2.boot.out <- boot.WAD.func(X=T341T2, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T341T2.boot.out
    T341T1v2.out <- boot.diff.wad(T341T1, T341T2, vars=c("density.g.ml", "copies", "tube", "tmt"), CI=0.90, draws=1000, tailed.test=1)
    T341T1v2.out

##########}__________________________________________________________________________________________________________


#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       use exponential growth model
  #       set prop.O.from.water=0.33 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.33, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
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




##########{___________Some examples of how to use the population-level functions_____________________________________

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

##########}__________________________________________________________________________________________________________


#Run all population-based r & flux calculations for all taxa:
  #NOTES: the treatments for time t (day 10) abundances are both the 16O and 18O treatments ('Time0' is the only treatment used for time 0)
  #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       use exponential growth model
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





