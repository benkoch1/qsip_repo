# This code imports the TM qSIP data sets and performs the basic calculations on the data


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("qSIP_repo/sample.vec.R")   #sample.vec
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
  source("qSIP_repo/U.sens.func.R")    #U.sens.func
  source("qSIP_repo/U.sens.plot.func.R")    #U.sens.plot.func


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

##########}__________________________________________________________________________________________________________


##########{___________Quality screening of the data: exclude replicates likely to have inadequate 16S data___________
      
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

##########}__________________________________________________________________________________________________________


##########{___________Calculate tube-level abundance of 16S genes for all replicates_________________________________
  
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

    #EXPLORATORY:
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
        hist(tubes.per.taxon, main="")
        abline(v=10.5, col="red")
        plot(x=1:length(tubes.per.taxon), y=as.numeric(tubes.per.taxon), type="l")
        abline(h=10.5, col="red")
        par(mfrow=c(1,1))
        # tubes.per.taxon[as.numeric(tubes.per.taxon) >= 11]
        length(tubes.per.taxon[as.numeric(tubes.per.taxon) >= 11])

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
        hist(tubes.per.taxon.18O, main="")
        abline(v=2.75, col="red")
        plot(x=1:length(tubes.per.taxon.18O), y=as.numeric(tubes.per.taxon.18O), type="l")
        abline(h=2.75, col="red")
        par(mfrow=c(1,1))
        # tubes.per.taxon.18O[as.numeric(tubes.per.taxon.18O) >= 3]
        length(tubes.per.taxon.18O[as.numeric(tubes.per.taxon.18O) >= 3])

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
        hist(tubes.per.taxon.not18O, main="")
        abline(v=7.5, col="red")
        plot(x=1:length(tubes.per.taxon.not18O), y=as.numeric(tubes.per.taxon.not18O), type="l")
        abline(h=7.5, col="red")
        par(mfrow=c(1,1))
        # tubes.per.taxon.not18O[as.numeric(tubes.per.taxon.not18O) >= 8]
        length(tubes.per.taxon.not18O[as.numeric(tubes.per.taxon.not18O) >= 8])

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
    T104T1v2.r.out <- boot.diff.r(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, CI=0.90, draws=1000)
    T104T1v2.r.out
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T104T1.tube.out <- boot.TUBE.func(X=T104T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T104T1.tube.out
  #Calculate the flux of carbon into biomass (with bootstrapped estimates of uncertainty) for taxon 104 as determined by 18O incorporation
    T104T1v2.f.out <- boot.diff.f(X.light=T104T1, X.heavy=T104T2, X.reference=T104ref, M.soil=Sdat, iso.compare="18O", days=10, vars=c("density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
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
  #       set prop.O.from.water=0.44 according to best estimate to date (based on data constraints); U has not been modified elsewhere in code; use find and replace to do so; (was originally set to 0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O)
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.44, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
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




#Calculate birth, death, and net growth and flux rates:________________________________________________________________________________________________________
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


#Graph the bootstrapped birth, death, and net growth and flux rates:___________________________________________________________________________________________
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
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.boot.CI.L, all.rates$f.death.boot.CI.L)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.boot.CI.U, all.rates$f.death.boot.CI.U)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000
  
      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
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
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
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
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }
  
      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:dim(DATA)[1], x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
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
          legend(x=x.max.f, y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:dim(DATA)[1], x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100000), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100000, x.max.f+100000)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100000), y0=tax.nums, x1=log10((uppers/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.gross <- curr.comp.ranked$f.gross.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.gross <- curr.comp.ranked$f.gross.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.gross/1000)+100000), y0=tax.nums, x1=log10((uppers.gross/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.gross/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.death <- curr.comp.ranked$f.death.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.death <- curr.comp.ranked$f.death.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.death/1000)+100000), y0=tax.nums, x1=log10((uppers.death/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.death/1000)+100000), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100000), y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100000)-((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04), log10(x.max.f+100000)+((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,20000,30000,40000,50000,60000,70000,80000,90000,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100000]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*dim(all.rates)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the observed birth, death, and (bootstrapped) net growth and flux rates:________________________________________________________________________________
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
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.obs, all.rates$d.obs)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.obs, all.rates$d.obs)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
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
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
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
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:dim(DATA)[1], x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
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
          legend(x=x.max.f, y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:dim(DATA)[1], x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100000), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100000, x.max.f+100000)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100000), y0=tax.nums, x1=log10((uppers/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.gross/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.death/1000)+100000), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100000), y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100000)-((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04), log10(x.max.f+100000)+((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,20000,30000,40000,50000,60000,70000,80000,90000,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100000]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*dim(all.rates)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates (no flux panel):____________________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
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
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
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
        legend(x=1.04*x.min.r, y=1.04*(dim(DATA)[1]-1), legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=0, yjust=1, xpd=NA)
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the observed birth, death, and (bootstrapped) net growth rates (no flux panel):_________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_observed.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.obs, all.rates$d.obs)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.obs, all.rates$d.obs)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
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
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=1.04*x.min.r, y=1.04*(dim(DATA)[1]-1), legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=0, yjust=1, xpd=NA)
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only (horizontal layout):___________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=4)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_horizontal.pdf", width=7.5, height=4)
      par(mai=c(0.29,0.47,0.60,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=tax.nums, y=mids.net, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(3,5,6,8,9,10,11,13,14,16,17,18,21,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(3,5,8,13,21))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,14,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(10,16))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(11,17))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=0.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(18))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=3.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=tax.nums, y=mids.b, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=tax.nums, y=mids.d, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=1-(0.02*(dim(DATA)[1]-1)), y=y.min.r, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[2]), as.character(phyla.cols[2]), "gray30"), pt.bg=c(as.character(phyla.cols[2]), "white", as.character(phyla.cols[2])), bty="o", cex=0.6, xjust=0, yjust=0, xpd=NA)
        abline(h=0, col="black")
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=1, line=0.4, cex=0.75)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=1.7, at=0, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only (horizontal layout - formatted for powerpoint):________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=6)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_horizontal_slide.pdf", width=10, height=6)
      par(mai=c(0.49,0.80,1.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          par(xpd=NA)
          if(!is.element(p, c(2,3,5,6,7,8,10,11,12,13,14,16,17,18,21,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.10, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(3,7,13,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.90, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(2,5,11,14))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.30, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(21))){
            text(x=mean(tax.nums)-5, y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.30, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(8,16))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=3.70, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,12,17))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=0.50, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(10,18))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=4.50, cex=1.1, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]

          arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col=as.character(phyla.cols[p]), bg="white")
          points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net growth", "reproduction", "death"), pch=21, col=c(as.character(phyla.cols[19]), as.character(phyla.cols[19]), "gray30"), pt.bg=c(as.character(phyla.cols[19]), "white", as.character(phyla.cols[19])), bty="o", pt.cex=1.5, cex=1.0, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col="black", lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only, without phyla (horizontal layout):____________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=3.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_growth_horizontal.pdf", width=7.5, height=3.5)
      par(mai=c(0.29,0.47,0.10,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        points(x=tax.nums, y=mids.net, pch=21, cex=0.6, col=phyla.cols[7], bg=phyla.cols[7])
        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7])
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=0.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=0.6, col="black", bg="white")
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U
        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="black", lwd=0.5)
        points(x=tax.nums, y=mids.d, pch=21, cex=0.6, col="black", bg="black")
        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net", "gross", "death"), pch=21, col=c(phyla.cols[7], "black", "black"), pt.bg=c(phyla.cols[7], "white", "black"), bty="o", cex=0.6, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col="red", lty=2)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Ranked taxon", side=1, line=0.4, cex=0.75)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=1.7, at=0, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only, without phyla (horizontal layout - formatted for powerpoint):_________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_growth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=1.5)
        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="red", lwd=1.5)
        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7], lwd=1.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col="black", bg="white")
        points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col="black", bg=phyla.cols[7])
        points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="black", bg="red")

        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net growth", "reproduction", "death"), pch=21, col=c("black", "black", "black"), pt.bg=c(phyla.cols[7], "white", "red"), bty="o", pt.cex=1.5, cex=1.0, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth rates only, without phyla (horizontal layout - formatted for powerpoint):________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_birth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$b.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=1.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col="black", bg="white")

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("reproduction (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped death rates only, without phyla (horizontal layout - formatted for powerpoint):________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_death_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$d.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="red", lwd=1.5)
        points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="black", bg="red")

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("mortality (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped net growth rates only, without phyla (horizontal layout - formatted for powerpoint):___________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_net_growth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7], lwd=1.5)
        points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col="black", bg=phyla.cols[7])

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Examine the distributions of birth, death, and net growth rates:______________________________________________________________________________________________
  #{
    #Histograms:
      par(mfrow=c(2,2))
      hist(all.rates$r.net.obs)
      hist(all.rates$r.net.boot.median)
      hist(all.rates$b.boot.median)
      hist(all.rates$d.boot.median)
      par(mfrow=c(1,1))
    #Histograms with log transformations:
      par(mfrow=c(2,2))
      hist(all.rates$r.net.obs)
      hist(all.rates$r.net.boot.median)
      hist(log10(all.rates$b.boot.median))    #excludes any negative birth rates
      hist(log10(-all.rates$d.boot.median))   #multiply death rates by -1 before taking the log
      par(mfrow=c(1,1))
    #K-S tests:
      ks.test(x=all.rates$r.net.obs, y=pnorm)
      ks.test(x=all.rates$r.net.boot.median, y=pnorm)
      ks.test(x=all.rates$b.boot.median, y=plnorm)
      ks.test(x=all.rates$d.boot.median, y=pnorm)
      ks.test(x=all.rates$d.boot.median, y=plnorm)
  #}


#Quick look at the sensitivity of the results to the parameter U (taxon 190):__________________________________________________________________________________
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
  

#More in-depth analysis of the sensitivity to U (all taxa):____________________________________________________________________________________________________
  #{
    #Create dataframes (two per taxon) of relevant variables across a range of values for U:
      #Example for taxon 190:
      set.seed(100)
      system.time(U.sens.T190 <- U.sens.func(DATA=data.melted, DATA.POP=ncopies.tube.melted, taxonID=190, time0="Time0", tmt1="16O", tmt2="18O", M.soil=Sdat, iso.compare="18O", days=10, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000, sens.seq=seq(0.01, 1, 0.01)))

    #Create graphs of relevant variables across a range of values for U (for a specific taxon):
      #Example for taxon 190:
      graphics.off()    
      # dev.new(width=8.5, height=11)
      pdf(file="qSIP_output/Figures/TM_U_sensitivity_taxon190.pdf", width=8.5, height=11)
      U.sens.plot.func(LIST=U.sens.T190, U=0.327, taxonID=190, selected.Us=seq(0.1,1,length.out=10))

      dev.off()

    #Conduct sensitivity analysis for all taxa; write output dataframes to files (two for each taxon); create a summary table of sensitivity results for all taxa:
      #Create a directory (if it doesn't exist already) for writing the taxon-specific data frames with sensitivity results:
        dir.create(path=paste(getwd(), "/qSIP_output/Sensitivity", sep=""), showWarnings=FALSE)
      #Set desired target U for analysis:
        U.target <- 0.327
      #Create a dataframe containing summary info from sensitivity analysis for all taxa:
        U.sens.all.taxa <- data.frame(taxon=levels(data.melted$taxon))
        U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.U <- U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.L <- U.sens.all.taxa$tot.copies.g.soil.t0.boot.median <- U.sens.all.taxa$tot.copies.g.soil.t0.obs <- rep(NA, length(U.sens.all.taxa$taxon))
        U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.U.at.U.target <- U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.L.at.U.target <- U.sens.all.taxa$light.copies.g.soil.tT.boot.median.at.U.target <- U.sens.all.taxa$light.copies.g.soil.tT.obs.at.U.target <- rep(NA, length(U.sens.all.taxa$taxon))
        U.sens.all.taxa$Tabun.less.equal.0abun.at.U.target.boot.median <- U.sens.all.taxa$Tabun.less.equal.0abun.at.U.target.obs <- rep(FALSE, length(U.sens.all.taxa$taxon))
        U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.obs <- U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.obs <- rep(NA, length(U.sens.all.taxa$taxon))
        U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.boot.median <- U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.boot.median <- rep(NA, length(U.sens.all.taxa$taxon))
      #Cycle through all taxa to create summary info from sensitivity analysis:
        set.seed(100)
        for(i in 1:length(U.sens.all.taxa$taxon)){
          curr.taxon <- as.character(U.sens.all.taxa$taxon[i])
          curr.U.sens.list <- U.sens.func(DATA=data.melted, DATA.POP=ncopies.tube.melted, taxonID=as.numeric(curr.taxon), time0="Time0", tmt1="16O", tmt2="18O", M.soil=Sdat, iso.compare="18O", days=10, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", vol=c(100, 50), CI=0.90, draws=1000, sens.seq=seq(0.01, 1, 0.01))
          U.target.index <- which(abs(curr.U.sens.list$U.sens$U-U.target) == min(abs(curr.U.sens.list$U.sens$U-U.target)))
          U.sens.all.taxa$tot.copies.g.soil.t0.obs[i] <- unique(curr.U.sens.list$U.sens$tot.copies.g.soil.t0.obs)
          U.sens.all.taxa$tot.copies.g.soil.t0.boot.median[i] <- unique(curr.U.sens.list$U.sens$tot.copies.g.soil.t0.boot.median)
          U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.L[i] <- unique(curr.U.sens.list$U.sens$tot.copies.g.soil.t0.boot.CI.L)
          U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.U[i] <- unique(curr.U.sens.list$U.sens$tot.copies.g.soil.t0.boot.CI.U)
          U.sens.all.taxa$light.copies.g.soil.tT.obs.at.U.target[i] <- curr.U.sens.list$U.sens$light.copies.g.soil.tT.obs[U.target.index]
          U.sens.all.taxa$light.copies.g.soil.tT.boot.median.at.U.target[i] <- curr.U.sens.list$U.sens$light.copies.g.soil.tT.boot.median[U.target.index]
          U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.L.at.U.target[i] <- curr.U.sens.list$U.sens$light.copies.g.soil.tT.boot.CI.L[U.target.index]
          U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.U.at.U.target[i] <- curr.U.sens.list$U.sens$light.copies.g.soil.tT.boot.CI.U[U.target.index]
          U.sens.all.taxa$Tabun.less.equal.0abun.at.U.target.obs[i] <- U.sens.all.taxa$light.copies.g.soil.tT.obs.at.U.target[i] <= U.sens.all.taxa$tot.copies.g.soil.t0.obs[i]
          U.sens.all.taxa$Tabun.less.equal.0abun.at.U.target.boot.median[i] <- U.sens.all.taxa$light.copies.g.soil.tT.boot.median.at.U.target[i] <= U.sens.all.taxa$tot.copies.g.soil.t0.boot.median[i]
          U.range.obs.indices <- which(curr.U.sens.list$U.sens$light.copies.g.soil.tT.obs <= curr.U.sens.list$U.sens$tot.copies.g.soil.t0.obs)
          if(length(U.range.obs.indices) > 0){
            U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.obs[i] <- min(curr.U.sens.list$U.sens$U[U.range.obs.indices])
            U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.obs[i] <- max(curr.U.sens.list$U.sens$U[U.range.obs.indices])
          }
          U.range.boot.indices <- which(curr.U.sens.list$U.sens$light.copies.g.soil.tT.boot.median <= curr.U.sens.list$U.sens$tot.copies.g.soil.t0.boot.median)
          if(length(U.range.boot.indices) > 0){
            U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.boot.median[i] <- min(curr.U.sens.list$U.sens$U[U.range.boot.indices])
            U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.boot.median[i] <- max(curr.U.sens.list$U.sens$U[U.range.boot.indices])
          }
          #Write the results (curr.U.sens.list$U.sens & curr.U.sens.list$U.sens.MW) to a text file:
          write.table(curr.U.sens.list$U.sens, paste("qSIP_output/Sensitivity/TM_U_sens_taxon_", sprintf("%03d", as.numeric(curr.taxon)), ".txt", sep=""), append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
          write.table(curr.U.sens.list$U.sens.MW, paste("qSIP_output/Sensitivity/TM_U_sens_MW_taxon_", sprintf("%03d", as.numeric(curr.taxon)), ".txt", sep=""), append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
        }
      #Description of the variables in the summary table (U.sens.all.taxa):
        # taxon                                                 ...  taxon
        # tot.copies.g.soil.t0.obs                              ...  Q.light.0.obs
        # tot.copies.g.soil.t0.boot.median                      ...  Q.light.0.boot.median
        # tot.copies.g.soil.t0.boot.CI.L                        ...  Q.light.0.boot.CI.L
        # tot.copies.g.soil.t0.boot.CI.U                        ...  Q.light.0.boot.CI.U
        # light.copies.g.soil.tT.obs.at.U.target                ...  Q.light.10.obs (calculated at the target value of U)
        # light.copies.g.soil.tT.boot.median.at.U.target        ...  Q.light.10.boot.median (calculated at the target value of U)
        # light.copies.g.soil.tT.boot.CI.L.at.U.target          ...  Q.light.10.boot.CI.L (calculated at the target value of U)
        # light.copies.g.soil.tT.boot.CI.U.at.U.target          ...  Q.light.10.boot.CI.U (calculated at the target value of U)
        # Tabun.less.equal.0abun.at.U.target.obs                ...  Q.light.10.obs <= Q.light.0.obs (at the target value of U)?
        # Tabun.less.equal.0abun.at.U.target.boot.median        ...  Q.light.10.boot.median <= Q.light.0.boot.median (at the target value of U)?
        # U.min.Tabun.less.equal.0abun.at.U.target.obs          ...  min of range in U for which Q.light.10.obs <= Q.light.0.obs
        # U.max.Tabun.less.equal.0abun.at.U.target.obs          ...  max of range in U for which Q.light.10.obs <= Q.light.0.obs
        # U.min.Tabun.less.equal.0abun.at.U.target.boot.median  ...  min of range in U for which Q.light.10.boot.median <= Q.light.0.boot.median
        # U.max.Tabun.less.equal.0abun.at.U.target.boot.median  ...  max of range in U for which Q.light.10.boot.median <= Q.light.0.boot.median

    #Create graphs of relevant variables across a range of values for U (for all taxa):
      graphics.off()
      #Create a vector of the taxon-specific sensitivity file names to use in plotting:
      all.sens.files <-list.files("qSIP_output/Sensitivity")
      MW.sens.files <- sort(all.sens.files[1:length(levels(data.melted$taxon))])
      sens.files <- sort(all.sens.files[(length(levels(data.melted$taxon))+1):length(all.sens.files)])
      # dev.new(width=8.5, height=11)
      pdf(file="qSIP_output/Figures/TM_U_sensitivity_all_taxa.pdf", width=8.5, height=11)
      for (i in 1:length(levels(data.melted$taxon))){
        curr.U.sens <- read.table(paste("qSIP_output/Sensitivity/", sens.files[i], sep=""), header=TRUE, sep="\t", colClasses="numeric")
        curr.U.sens.MW <- read.table(paste("qSIP_output/Sensitivity/", MW.sens.files[i], sep=""), header=TRUE, sep="\t", colClasses="numeric")
        curr.taxon <- gsub(pattern=".+\\_(\\d+)\\.txt", replacement="\\1", x=sens.files[i], perl=TRUE)   #get the ID (name) of the current taxon
        curr.U.sens.list <- list(U.sens=curr.U.sens, U.sens.MW=curr.U.sens.MW)
        U.sens.plot.func(LIST=curr.U.sens.list, U=0.327, taxonID=as.numeric(curr.taxon), selected.Us=seq(0.1,1,length.out=10))
      }
      dev.off()

    #Create a summary graph of the abundance of unlabeled 'light' copies (t=0, t=10) at U=0.327 (all taxa):
      graphics.off()
      # dev.new(width=9.7, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_unlabeled_abundance.pdf", width=9.7, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(U.sens.all.taxa$tot.copies.g.soil.t0.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(U.sens.all.taxa)[1]), ranks)
      x.mins.N <- c(U.sens.all.taxa$tot.copies.g.soil.t0.obs, U.sens.all.taxa$tot.copies.g.soil.t0.boot.median, U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.L, U.sens.all.taxa$light.copies.g.soil.tT.obs.at.U.target, U.sens.all.taxa$light.copies.g.soil.tT.boot.median.at.U.target, U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.L.at.U.target)
      x.maxs.N <- c(U.sens.all.taxa$tot.copies.g.soil.t0.obs, U.sens.all.taxa$tot.copies.g.soil.t0.boot.median, U.sens.all.taxa$tot.copies.g.soil.t0.boot.CI.U, U.sens.all.taxa$light.copies.g.soil.tT.obs.at.U.target, U.sens.all.taxa$light.copies.g.soil.tT.boot.median.at.U.target, U.sens.all.taxa$light.copies.g.soil.tT.boot.CI.U.at.U.target)
      x.min.N <- min(x.mins.N[x.mins.N != -Inf], na.rm=TRUE)
      x.max.N <- max(x.maxs.N[x.maxs.N != Inf], na.rm=TRUE)

      N.add.panel <- function(DATA, first){
        plot(y=1:dim(DATA)[1], x=DATA$tot.copies.g.soil.t0.boot.median[tax.order$ranks], type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.N, x.max.N), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.0 <- curr.comp.ranked$tot.copies.g.soil.t0.boot.median[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.0 <- curr.comp.ranked$tot.copies.g.soil.t0.boot.CI.L[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.0 <- curr.comp.ranked$tot.copies.g.soil.t0.boot.CI.U[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.0)-1)
          counter <- counter+length(mids.0)
          points(x=mids.0, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.0, y0=tax.nums, x1=uppers.0, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          if (first){
            par(xpd=NA)
            if(!is.element(p, c(5,6,9,10,16,17,20,21))){
              text(x=x.max.N*0.8, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
            }
            else if (is.element(p, c(5,10))){
              text(x=x.max.N*0.8, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
            }
            else if (is.element(p, c(16,20))){
              text(x=x.max.N*0.8, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
            }
            else if (is.element(p, c(6,9,17,21))){
              text(x=x.max.N*0.8, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
            }
            par(xpd=FALSE)
          }
          mids.T <- curr.comp.ranked$light.copies.g.soil.tT.boot.median.at.U.target[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.T <- curr.comp.ranked$light.copies.g.soil.tT.boot.CI.L.at.U.target[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.T <- curr.comp.ranked$light.copies.g.soil.tT.boot.CI.U.at.U.target[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.T, y0=tax.nums, x1=uppers.T, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.T, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.0.obs <- curr.comp.ranked$tot.copies.g.soil.t0.obs[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.0.obs, y=tax.nums, pch=24, cex=0.3, col="gray30", bg=as.character(phyla.cols[p]))
          mids.T.obs <- curr.comp.ranked$light.copies.g.soil.tT.obs.at.U.target[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.T.obs, y=tax.nums, pch=24, cex=0.3, col=as.character(phyla.cols[p]), bg="white")
        }
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("Abundance (16S copies g soil"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        if (first){
          axis(side=1, at=c(x.min.N-((x.max.N-x.min.N)*0.04), x.max.N+((x.max.N-x.min.N)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          axis(side=2, at=c(1-((dim(DATA)[1]-1)*0.04), dim(DATA)[1]+((dim(DATA)[1]-1)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        else {
          axis(side=1, at=c(x.min.N-((x.max.N-x.min.N)*0.04), x.max.N+((x.max.N-x.min.N)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
        }
      }

      N.add.panel(DATA=U.sens.all.taxa, first=TRUE)
      mtext("(full scale)", side=3, line=0, cex=0.85)
      par(xpd=NA)
      legend(x=x.max.N, y=dim(U.sens.all.taxa)[1]-20, legend=c("time 0, boot", "time 10, boot", "time 0, obs", "time 10, obs"), pch=c(21,21,24,24), pt.cex=c(0.6, 0.6, 0.3, 0.3), col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30", as.character(phyla.cols[12])), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12]), "white"), bty="o", cex=0.6, xjust=0.5, yjust=1)
      par(xpd=FALSE)
      x.max.N <- 1000000000
      N.add.panel(DATA=U.sens.all.taxa, first=FALSE)
      mtext("(zoomed in)", side=3, line=0, cex=0.85)
      # legend(x=0.5*x.max.N, y=0.6*dim(U.sens.all.taxa)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      rm(N.add.panel)
      par(mfcol=c(1,1))

      dev.off()  

    #Plot of ranked taxa vs range in U (obs, boot) for which Q.light.10 <= Q.light.0
      graphics.off()
      # dev.new(width=3.75+1.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_U_ranges.pdf", width=3.75+1.5, height=7.5)
      par(mfcol=c(1,1))
      par(mai=c(0.44,0.42,0.2,1.55), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.obs)
      tax.order <- data.frame(axis.loc=seq(1, dim(U.sens.all.taxa)[1]), ranks)
      x.mins.U <- c(U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.obs, U.sens.all.taxa$U.min.Tabun.less.equal.0abun.at.U.target.boot.median)
      x.maxs.U <- c(U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.obs, U.sens.all.taxa$U.max.Tabun.less.equal.0abun.at.U.target.boot.median)
      x.min.U <- min(x.mins.U[x.mins.U != -Inf], na.rm=TRUE)
      x.max.U <- max(x.maxs.U[x.maxs.U != Inf], na.rm=TRUE)

      U.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$U.max.Tabun.less.equal.0abun.at.U.target.obs[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.U, x.max.U), main="")
        abline(v=0.327, col="black", lwd=0.5)
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          lowers.o <- curr.comp.ranked$U.min.Tabun.less.equal.0abun.at.U.target.obs[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.o <- curr.comp.ranked$U.max.Tabun.less.equal.0abun.at.U.target.obs[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(lowers.o)-1)
          counter <- counter+length(lowers.o)
          arrows(x0=lowers.o, y0=tax.nums, x1=uppers.o, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=2.5)
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.U, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0.2, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.U, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.7, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.U, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3.2, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.U, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=4.7, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          lowers.b <- curr.comp.ranked$U.min.Tabun.less.equal.0abun.at.U.target.boot.median[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$U.max.Tabun.less.equal.0abun.at.U.target.boot.median[as.character(curr.comp.ranked$taxon) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.b, y0=tax.nums, x1=uppers.b, y1=tax.nums, length=0, angle=90, code=3, col="gray30", lwd=1.0)
          arrows(x0=lowers.b, y0=tax.nums, x1=uppers.b, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
        }
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("U", side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      U.add.panel(DATA=U.sens.all.taxa)
      mtext("Range in U for which Q.light.10 <= Q.light.0", side=3, line=0, cex=0.85)
      par(xpd=NA)
      legend(x=1.537, y=dim(U.sens.all.taxa)[1]+((dim(U.sens.all.taxa)[1]-1)*0.07), legend=c("for obs Q.light", "for boot Q.light"), lwd=c(2.5, 1.0), col=c(as.character(phyla.cols[12]), "gray30"), bty="o", cex=0.6, xjust=1, yjust=1)
      legend(x=1.537, y=dim(U.sens.all.taxa)[1]+((dim(U.sens.all.taxa)[1]-1)*0.07), legend=c("for obs Q.light", "for boot Q.light"), lwd=c(2.5, 0.5), col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
      par(xpd=FALSE)
      # legend(x=0.5*x.max.U, y=0.6*dim(U.sens.all.taxa)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      rm(U.add.panel)
      par(mfcol=c(1,1))

      dev.off()  

    #Write the sensitivity summary results for all taxa (U.sens.all.taxa) to a text file:
      write.table(U.sens.all.taxa, "qSIP_output/TM_U_sens_all_taxa.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #}


#Get the observed total copies per gram of soil at time t for each taxon:______________________________________________________________________________________
  #{
    #Create a vector of the taxon-specific sensitivity file names to use in plotting:
      all.sens.files <-list.files("qSIP_output/Sensitivity")
      sens.files <- sort(all.sens.files[(length(levels(data.melted$taxon))+1):length(all.sens.files)])
    #Create a data frame containing the number of total copies per gram of soil at Time t (observed) for all taxa:
      all.abund.tT <- data.frame(matrix(NA, nrow=length(levels(data.melted$taxon)), ncol=2))
      names(all.abund.tT) <- c("taxon", "tot.copies.g.soil.tT.obs")
      for (i in 1:length(levels(data.melted$taxon))){
        curr.U.sens <- read.table(paste("qSIP_output/Sensitivity/", sens.files[i], sep=""), header=TRUE, sep="\t", colClasses="numeric")
        curr.taxon <- gsub(pattern=".+\\_(\\d+)\\.txt", replacement="\\1", x=sens.files[i], perl=TRUE)   #get the ID (name) of the current taxon
        all.abund.tT$taxon[i] <- as.numeric(curr.taxon)
        all.abund.tT$tot.copies.g.soil.tT.obs[i] <- unique(curr.U.sens$tot.copies.g.soil.tT.obs)
      }
      summary(all.abund.tT)
  #}


#Plot rates vs. number of copies/g.soil for all 3 rates (r.net, b, d) at both levels of abundance (T0 & Tt):___________________________________________________
  #{
    #Verify that taxa are in same order in each data.frame:
      summary(U.sens.all.taxa)
      summary(all.rates)
      sum(all.rates$taxonID != U.sens.all.taxa$taxon)
      sum(as.numeric(as.character(all.rates$taxonID)) != all.abund.tT$taxon)
      sum(as.numeric(as.character(U.sens.all.taxa$taxon)) != all.abund.tT$taxon)
    #Create the plots (with all rates on arithmetic axis):
      par(mfrow=c(2,3))
      plot(y=all.rates$d.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="d.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$d.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$b.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="b.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$b.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$r.net.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$r.net.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$d.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="d.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      plot(y=all.rates$b.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="b.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      plot(y=all.rates$r.net.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      par(mfrow=c(1,1))
    #Look at regressions:
      # d vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$d.boot.median
        summary(lm(Y.temp~X.temp))
      # b vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$b.boot.median
        summary(lm(Y.temp~X.temp))
      # r.net vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$r.net.boot.median
        summary(lm(Y.temp~X.temp))
      # d vs copies.Tt:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$d.boot.median
        summary(lm(Y.temp~X.temp))
      # b vs copies.T0:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$b.boot.median
        summary(lm(Y.temp~X.temp))
      # r.net vs copies.T0:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$r.net.boot.median
        summary(lm(Y.temp~X.temp))

      #Create the plots (with all b & d rates on log10 axis):
        par(mfrow=c(2,3))
        plot(y=log10(-all.rates$d.boot.median), x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(abs(d.boot.median)) (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)")
        abline(lm(log10(-all.rates$d.boot.median)~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
        plot(y=log10(all.rates$b.boot.median), x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(b.boot.median) (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)")
        plot(y=all.rates$r.net.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
        abline(lm(all.rates$r.net.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
        plot(y=log10(-all.rates$d.boot.median), x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(abs(d.boot.median)) (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)")
        plot(y=log10(all.rates$b.boot.median), x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(b.boot.median) (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)")
        abline(lm(log10(all.rates$b.boot.median)~log10(all.abund.tT$tot.copies.g.soil.tT.obs)), col="red", lwd=3)
        plot(y=all.rates$r.net.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
        par(mfrow=c(1,1))
      #Look at regressions:
        # d vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- log10(-all.rates$d.boot.median)
          summary(lm(Y.temp~X.temp))
        # b vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- log10(all.rates$b.boot.median)
          summary(lm(Y.temp~X.temp))
        # r.net vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- all.rates$r.net.boot.median
          summary(lm(Y.temp~X.temp))
        # d vs copies.Tt:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- log10(-all.rates$d.boot.median)
          summary(lm(Y.temp~X.temp))
        # b vs copies.T0:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- log10(all.rates$b.boot.median)
          summary(lm(Y.temp~X.temp))
        # r.net vs copies.T0:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- all.rates$r.net.boot.median
          summary(lm(Y.temp~X.temp))

      #Look at the relationship between birth rate and net growth rate:
        plot(y=all.rates$r.net.boot.median, x=log10(all.rates$b.boot.median), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(b.boot.median) (day-1)")
        abline(lm(all.rates$r.net.boot.median~log10(all.rates$b.boot.median)), col="red", lwd=3)
        summary(lm(all.rates$r.net.boot.median~log10(all.rates$b.boot.median)))
      
        graphics.off()
  #}


#Estimate assemblage-level turnover rates and compare to literature values using radiolabeled nucleotides/amino acids:_________________________________________
  #{
    #Calculate assemblage-level turnover using death rates (convert death rates to positive values) and initial abundances:
      graphics.off()
      assemblage.turnover.d <- sum(-all.rates$d.boot.median*U.sens.all.taxa$tot.copies.g.soil.t0.obs) / sum(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
      assemblage.turnover.d
    #Calculate assemblage-level turnover using birth rates and initial abundances:
      assemblage.turnover.b <- sum(all.rates$b.boot.median*U.sens.all.taxa$tot.copies.g.soil.t0.obs) / sum(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
      assemblage.turnover.b
    #Import literature values for bacterial assemblage-level turnover from Rousk & Baath 2011 (Table 1):
      Lit.turnover <- read.table("qSIP_data/Lit_turnover_for_R.txt", header=TRUE, sep="\t")
      summary(Lit.turnover)
    #Graph literature turnover values to compare with those from these data (rough graph):
      x.values.lit <- (1:dim(Lit.turnover)[1])-1
      plot(y=Lit.turnover$mean.turnover.rate.days, x=x.values.lit, bty="l", type="p", pch=21, col="black", bg="black", xlim=c(0,100), ylim=c(0,max(Lit.turnover[,4:6], na.rm=TRUE)))
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3)
      points(x=15, y=assemblage.turnover.d, pch=21, col="black", bg="red")    #death rate is more reflective of true turnover than is birth rate
      points(x=15, y=assemblage.turnover.b, pch=21, col="black", bg="green")
  #}


#Graph the literature bacterial assemblage turnover rates in comparison to those estimated here - formatted for powerpoint):___________________________________
  #{
    #Turnover rates - in units of day-1:
      graphics.off()
      # dev.new(width=3.5, height=5)
      pdf(file="qSIP_output/Figures/TM_assemblage_turnover_comparison_slide.pdf", width=3.5, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      y.mins <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.maxs <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.min <- min(y.mins[y.mins != -Inf], na.rm=TRUE)
      y.max <- max(y.maxs[y.maxs != Inf], na.rm=TRUE)
      x.values.lit <- (1:dim(Lit.turnover)[1])-1

      plot(y=c(1,1), x=c(0,15), type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min, y.max), main="")
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3, col="black", lwd=1.5)
      points(x=x.values.lit, y=Lit.turnover$mean.turnover.rate.days, pch=21, cex=1.5, col="black", bg="black")
      points(x=13.5, y=assemblage.turnover.d, pch=21, cex=1.5, col="black", bg="red")    #death rate is more reflective of true turnover than is birth rate

      par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
      axis(side=1, at=0:15, labels=NA, tck=0, las=1, cex.axis=1.0)
      mtext("Literature values", side=1, line=1.4, at=5.5, cex=1.6)
      par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
      axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
      mtext(expression(paste("Assemblage turnover rate (day"^-1, ")", sep="")), side=2, line=2.6, cex=1.6)

      dev.off()
  #}


#Graph the literature bacterial assemblage turnover rates only - formatted for powerpoint):____________________________________________________________________
  #{
    #Turnover rates - in units of day-1:
      graphics.off()
      # dev.new(width=3.5, height=5)
      pdf(file="qSIP_output/Figures/TM_assemblage_turnover_literature_only_slide.pdf", width=3.5, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      y.mins <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.maxs <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.min <- min(y.mins[y.mins != -Inf], na.rm=TRUE)
      y.max <- max(y.maxs[y.maxs != Inf], na.rm=TRUE)
      x.values.lit <- (1:dim(Lit.turnover)[1])-1

      plot(y=c(1,1), x=c(0,15), type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min, y.max), main="")
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3, col="black", lwd=1.5)
      points(x=x.values.lit, y=Lit.turnover$mean.turnover.rate.days, pch=21, cex=1.5, col="black", bg="black")

      par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
      axis(side=1, at=0:15, labels=NA, tck=0, las=1, cex.axis=1.0)
      mtext("Literature values", side=1, line=1.4, at=5.5, cex=1.6)
      par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
      axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
      mtext(expression(paste("Assemblage turnover rate (day"^-1, ")", sep="")), side=2, line=2.6, cex=1.6)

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











