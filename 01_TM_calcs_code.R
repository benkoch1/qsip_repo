# This code imports the TM qSIP data sets and performs the basic calculations on the data


graphics.off()	#close all graphics windows


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("qSIP_repo/sample.vec.R")                #sample.vec
  source("qSIP_repo/WAD.func.R")                  #WAD.func
  source("qSIP_repo/fit.norm.func.R")             #fit.norm.func
  source("qSIP_repo/boot.WAD.func.R")             #boot.WAD.func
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


#Read in lab qSIP data (obtained from Theresa) to get the qPCR and tube-level information:
  #NOTE: treatment code names cannot contain spaces
  labdata <- read.table("qSIP_data/TM_qSIP_data.txt", header=T, sep="\t", stringsAsFactors=T)
    #Create tube IDs and add fraction numbers to 'data'
      #Assign tube numbers according to replicate ID and treatment ID:
        tube.key <- data.frame(tube=1:15, rep=rep(c(1,2,3,4,5), each=3), tmt=rep(c("Time0", "16O", "18O"), times=5))
      tube <- numeric(dim(labdata)[1])
      for (i in 1:dim(labdata)[1]){
        tube[i] <- tube.key$tube[tube.key$rep == labdata$rep[i] & tube.key$tmt == labdata$tmt[i]]
      }
      fraction <- gsub(pattern="^([^\\-])$", replacement=NA, x=labdata$sample, perl=TRUE)      #samples without a '-' in thier 'sample' name get an 'NA' for 'fraction'
      fraction <- gsub(pattern="(.*)(\\d)\\-(.+)", replacement="\\3", x=fraction, perl=TRUE)   #all other samples get the last digits in their 'sample' name for 'fraction'
      fraction <- as.numeric(as.character(fraction))
      labdata <- data.frame(tube, fraction, labdata)
      summary(labdata)


#Import soil extraction data & calculate mass of soil represented by the DNA in each tube:
  Sdat <- read.table("qSIP_data/TM_SoilExtractionData.txt", header=TRUE, sep="\t")
  #Add tube IDs, rep, and tmt to 'Sdat':
    tmt <- gsub(pattern="^([^\\-])$", replacement="Time0", x=Sdat$sample, perl=TRUE)           #samples without a '-' in thier 'sample' name get are 'Time0' treatments
    tmt <- gsub(pattern="(.*)\\-(\\d+)", replacement="\\1", x=tmt, perl=TRUE)                  #all other samples get the prefix in 'sample' name as their treatment code
    tmt <- factor(as.character(tmt))
    rep <- gsub(pattern="(.*)\\-(\\d+)", replacement="\\2", x=Sdat$sample, perl=TRUE)          #the second number in the 'sample' name is the rep; samples without a '-' in thier 'sample' name get that full string for 'rep'
    rep <- as.numeric(as.character(rep))
    Sdat <- data.frame(rep, tmt, Sdat)
    tube <- numeric(dim(Sdat)[1])
    for (i in 1:dim(Sdat)[1]){
      tube[i] <- tube.key$tube[tube.key$rep == Sdat$rep[i] & tube.key$tmt == Sdat$tmt[i]]
    }
    Sdat <- data.frame(tube, Sdat)
    Sdat
    summary(Sdat)

#Read in the mapping file (obtained from Michaela Hayer) to translate the sample codes in the sequence data into meaningful treatment, tube, and fraction information:
  map <- read.table("qSIP_data/TM_mapping_file.txt", header=T, sep="\t", comment.char="", stringsAsFactors=F)
  #Edit the mapping file so that variable names and codes match those in the lab qSIP data:
    names(map) <- c("SampleID", "sample.rep.fraction", "tmt", "description")
    map$tmt[map$tmt == "C"] <- "Time0"
    map$sample.rep.fraction <- factor(map$sample.rep.fraction)
    map$tmt <- factor(map$tmt)
    map$description <- factor(map$description)
    #Add tube IDs, rep, and fraction numbers to 'map'
      rep <- gsub(pattern="^(\\d+)\\.(\\d+)\\.(\\d+)$", replacement="\\2", x=map$sample.rep.fraction, perl=TRUE)   #the second number in the 'sample' name is the rep; samples without a '.' in thier 'sample' name get that full string for 'rep'
      rep <- as.numeric(as.character(rep))
      map <- data.frame(map, rep)
      tube <- numeric(dim(map)[1])
      for (i in 1:dim(map)[1]){
        tube[i] <- tube.key$tube[tube.key$rep == map$rep[i] & tube.key$tmt == map$tmt[i]]
      }
      fraction <- gsub(pattern="^([^\\.]$)", replacement=NA, x=map$sample.rep.fraction, perl=TRUE)                 #samples without a '.' in thier 'sample' name get an 'NA' for 'fraction'
      fraction <- gsub(pattern="(.*)(\\d)\\.(.+)", replacement="\\3", x=fraction, perl=TRUE)                       #all other samples get the last digits in their 'sample' name for 'fraction'
      fraction <- as.numeric(as.character(fraction))
      map <- data.frame(map, tube, fraction)
      summary(map)
  

#Import raw sequencing data & save taxon names to create a dataframe of taxonomic codes and data:
  #NOTE: there are 5 versions of the sequencing data:
  # 1) 'Gdata'  genus-level (L6) BIOM table (sample x taxon abundance table) with relative abundances calculated after filtering out taxa using the 0.005% threshold
  # 2) 'Sdata'  species-level (L7) BIOM table (sample x taxon abundance table) with relative abundances calculated after filtering out taxa using the 0.005% threshold
  # 3) 'O5data'  OTU-level BIOM table (sample x taxon abundance table) with raw sequence counts; this dataset was filtered to remove OTUs below the 0.005% threshold
  # 4) 'O12data'  OTU-level BIOM table (sample x taxon abundance table) with raw sequence counts; this dataset was filtered to remove singleton and doubleton OTUs
  # 5) 'O1data'  OTU-level BIOM table (sample x taxon abundance table) with raw sequence counts; this dataset was filtered to remove only singleton OTUs
  
  #Genus-level relative abundance data after 0.005% filtering:
  #Read in raw sequencing and taxonomy output file obtained from Michaela Hayer & format it properly (separate import steps for the taxonomy/names and the data itself):
    #First, read in the raw data with column headings:
      Gdata1 <- read.table("qSIP_data/TM_uc_97_non_chimeras_otu_table_no_low_sample_filtered_.005%filtered_L6.txt", header=T, sep="\t", stringsAsFactors=F)
      dim(Gdata1)
    #Transpose the data so that each taxon is a column:
      Gdata1 <- t(Gdata1)
      dim(Gdata1)
    #Extract and format the row names; these are the sample IDs:
      SampleID <- gsub(pattern="X(.+)", replacement="\\1", x=row.names(Gdata1)[2:dim(Gdata1)[1]], perl=TRUE)
    #Store the taxon names as a vector:
      taxa.names <- Gdata1[1,]
    #Second, read in the raw data without headers so that columns are formatted as numeric:
      Gdata2 <- read.table("qSIP_data/TM_uc_97_non_chimeras_otu_table_no_low_sample_filtered_.005%filtered_L6.txt", skip=1, header=F, sep="\t", stringsAsFactors=F)
      dim(Gdata2)
    #Transpose the data so that each taxon is a column (skip the first column, since it contains the taxon names):
      Gdata2 <- t(Gdata2[,2:dim(Gdata2)[2]])
      dim(Gdata2)
      Gdata <- Gdata2
    #Append the column of sample IDs to the correctly formatted data and assign the taxon names as the names for all other columns:
      Gdata <- data.frame(SampleID, Gdata)
      names(Gdata)[2:dim(Gdata)[2]] <- taxa.names
      Gdata$SampleID <- as.numeric(as.character(Gdata$SampleID))
      row.names(Gdata) <- 1:dim(Gdata)[1]
      dim(Gdata)

  #Create a dataframe of numeric taxonomic codes and taxonomic classifications:
    length(taxa.names)
    taxa.id <- data.frame(taxon=seq(1, length(taxa.names)), code=taxa.names)
    taxa.id$kingdom <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\1", x=taxa.names, perl=TRUE))
    taxa.id$phylum <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\2", x=taxa.names, perl=TRUE))
    taxa.id$class <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\3", x=taxa.names, perl=TRUE))
    taxa.id$order <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\4", x=taxa.names, perl=TRUE))
    taxa.id$family <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\5", x=taxa.names, perl=TRUE))
    taxa.id$genus <- factor(gsub(pattern="[k__]*(.*)\\;[p__]*(.*)\\;[c__]*(.*)\\;[o__]*(.*)\\;[f__]*(.*)\\;[g__]*(.*)", replacement="\\6", x=taxa.names, perl=TRUE))
    #Replace blank cells in 'taxa.id' with NAs:
    taxa.id[taxa.id == ""] <- NA
      #Re-convert the factor columns to factor (to eliminate the level for the blanks):
      taxa.id$kingdom <- factor(taxa.id$kingdom)
      taxa.id$phylum <- factor(taxa.id$phylum)
      taxa.id$class <- factor(taxa.id$class)
      taxa.id$order <- factor(taxa.id$order)
      taxa.id$family <- factor(taxa.id$family)
      taxa.id$genus <- factor(taxa.id$genus)

  #Rename taxa columns in 'data'; columns 2 and up are given the unique numeric identifier code for taxon from the "taxa.id" data frame:
    names(Gdata)[2:ncol(Gdata)] <- taxa.id$taxon


#Combine the lab qSIP data and the sequencing data into one master data file by using the mapping file:
    data1 <- merge(map, Gdata, all.x=TRUE)
    row.names(data1) <- 1:dim(data1)[1]
    data.all <- merge(labdata, data1, all.x=TRUE)
    row.names(data.all) <- 1:dim(data.all)[1]


##########{___________Quality screening of the data: identify & exclude density outliers_____________________________

  #Identify & exclude outlier density fractions that should be excluded because water mixed in with the CsCl at the light (top) end:
    par(mfrow=c(3,2))
    for (i in 1:length(levels(factor(as.character(data.all$rep))))){
      plot(x=data.all$density.g.ml[data.all$tmt == "16O" & data.all$rep == i], y=data.all$DNA.ng.ul[data.all$tmt == "16O" & data.all$rep == i], pch=21, bg="blue", col="black", xlab="density (g/ml)", ylab="[DNA] (ng/ul)", main=paste("rep ", i, sep=""))
      points(x=data.all$density.g.ml[data.all$tmt == "18O" & data.all$rep == i], y=data.all$DNA.ng.ul[data.all$tmt == "18O" & data.all$rep == i], pch=21, bg="red", col="black", cex=0.6)
      abline(v=1.65) 
    }
    par(mfrow=c(1,1))
    #View on a shorter axis as DNA concentration:
      par(mfrow=c(3,2))
      for (i in 1:length(levels(factor(as.character(data.all$rep))))){
        plot(x=data.all$density.g.ml[data.all$tmt == "16O" & data.all$rep == i], y=data.all$DNA.ng.ul[data.all$tmt == "16O" & data.all$rep == i], pch=21, bg="blue", col="black", xlim=c(1.575, max(data.all$density.g.ml, na.rm=TRUE)), xlab="density (g/ml)", ylab="[DNA] (ng/ul)", main=paste("rep ", i, sep=""))
        points(x=data.all$density.g.ml[data.all$tmt == "18O" & data.all$rep == i], y=data.all$DNA.ng.ul[data.all$tmt == "18O" & data.all$rep == i], pch=21, bg="red", col="black", cex=0.6)
        abline(v=1.65) 
      }
      par(mfrow=c(1,1))
    #View on a shorter axis as number of 16S copies:
      par(mfrow=c(3,2))
      for (i in 1:length(levels(factor(as.character(data.all$rep))))){
        plot(x=data.all$density.g.ml[data.all$tmt == "16O" & data.all$rep == i], y=data.all$qPCR.16S.copies.ul[data.all$tmt == "16O" & data.all$rep == i], pch=21, bg="blue", col="black", xlim=c(1.575, max(data.all$density.g.ml, na.rm=TRUE)), xlab="density (g/ml)", ylab="copies/ul", main=paste("rep ", i, sep=""))
        points(x=data.all$density.g.ml[data.all$tmt == "18O" & data.all$rep == i], y=data.all$qPCR.16S.copies.ul[data.all$tmt == "18O" & data.all$rep == i], pch=21, bg="red", col="black", cex=0.6)
        abline(v=1.65) 
      }
      par(mfrow=c(1,1))

      graphics.off()

    #Exclude fractions that are less than 1.65 g/ml:
      data <- data.all[data.all$density.g.ml >= 1.65 | is.na(data.all$density.g.ml),]

##########}__________________________________________________________________________________________________________


##########{___________Calculate 16S copies per uL & 'melt' data into long format; merge in taxa data_________________
  
  #Add a column for the sum of proportional abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,17:ncol(data)])

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all 'true' taxa are included and they already sum to 1
  #OTUs were filtered to include only those ≥0.005% of total sequences.
  #The excluded OTUs can be considered erroneous and therefore it is proper to exclude them before calculating relative abundances, as was done in this case.
    data$sum.abundance

  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL
    ncopies <- data$qPCR.16S.copies.ul*data[,17:(ncol(data)-1)]
    ncopies <- cbind(data[,1:16], ncopies)  # add first 16 columns of data to ncopies

  #Melt data into long format by rep, tmt, density , DNA.ng.ul, etc.;
  #Do this for ncopies and for relative abundance, then merge these to into 1 masterfile: data.melted
    ncopies.melted <- melt(data=ncopies, id.vars=c("tube", "fraction", "rep", "tmt", "sample", "nD", "density.g.ml", "DNA.ng.ul", "DNA.percent.tube", "qPCR.16S.copies.ul", "qPCR.DNA.ng.ul", "ng.DNA.g.soil.calc", "copies.g.soil.calc", "SampleID"), measure.vars=as.character(1:364), variable.name="taxon", value.name="copies")
    rel.abundance.melted <- melt(data=data, id.vars=c("tube", "fraction", "rep", "tmt", "sample", "nD", "density.g.ml", "DNA.ng.ul", "DNA.percent.tube", "qPCR.16S.copies.ul", "qPCR.DNA.ng.ul", "ng.DNA.g.soil.calc", "copies.g.soil.calc", "SampleID"), measure.vars=as.character(1:364), variable.name="taxon", value.name="rel.abundance")
    data.melted <- merge(ncopies.melted, rel.abundance.melted)

  #Merge taxa data (not including the 'code column') and reorder data frame by taxon, tube (rep & treatment), and fraction:
    data.melted <- merge(data.melted, taxa.id[,c(1,3:8)])
    data.melted <- data.melted[order(data.melted$taxon, data.melted$tube, data.melted$fraction),]
    rownames(data.melted) <- 1:dim(data.melted)[1]

##########}__________________________________________________________________________________________________________


##########{___________Calculate tube-level abundance of 16S genes for all replicates_________________________________
  
#Create a tube-level 16S dataset using tube-level data from the Time0 samples and by creating analagous tube-level data from the fraction-based dataset (assume tube = sum of fractions; see the check on this assumption below):
  #Create an empty data frame:
    ncopies.tube <- data.frame(matrix(NA, nrow=length(levels(factor(ncopies$rep))) * length(levels(ncopies$tmt)), ncol=5+dim(ncopies)[2]-16))
    names(ncopies.tube) <- c("tube", "rep", "tmt", "DNA.ng.ul", "qPCR.16S.copies.ul", names(ncopies)[17:dim(ncopies)[2]])
    # ncopies.tube[,] <- NA

  #Calculate number of copies per uL:
    for (k in unique(ncopies$tube)){
      ncopies.tube$tube[k] <- k
      if (unique(ncopies$tmt[ncopies$tube == k]) == "Time0"){
        ncopies.tube$rep[k] <- unique(ncopies$rep[ncopies$tube == k & is.na(ncopies$fraction)])
        ncopies.tube$tmt[k] <- as.character(unique(ncopies$tmt[ncopies$tube == k & is.na(ncopies$fraction)]))
        ncopies.tube$qPCR.16S.copies.ul[k] <- unique(ncopies$qPCR.16S.copies.ul[ncopies$tube == k & is.na(ncopies$fraction)])
        ncopies.tube$DNA.ng.ul[k] <- unique(ncopies$DNA.ng.ul[ncopies$tube == k & is.na(ncopies$fraction)])
        ncopies.tube[k,6:dim(ncopies.tube)[2]] <- apply(ncopies[ncopies$tube == k & is.na(ncopies$fraction), 17:dim(ncopies)[2]], 2, sum, na.rm=TRUE)
      }
      else {
        ncopies.tube$rep[k] <- unique(ncopies$rep[ncopies$tube == k])
        ncopies.tube$tmt[k] <- as.character(unique(ncopies$tmt[ncopies$tube == k]))
        ncopies.tube[k,6:dim(ncopies.tube)[2]] <- apply(ncopies[ncopies$tube == k, 17:dim(ncopies)[2]], 2, sum, na.rm=TRUE)
        ncopies.tube$qPCR.16S.copies.ul[k] <- sum(ncopies.tube[k,6:dim(ncopies.tube)[2]])
        ncopies.tube$DNA.ng.ul[k] <- Sdat$mean.qubit.ng.ul[Sdat$tube == k]
      }
    }
    ncopies.tube$tmt <- factor(ncopies.tube$tmt)
    ncopies.tube[,1:10]
    
  #Check that the sum of copies/uL across all taxa is the same as the tube-level estimate of total copies/uL:
    data.frame(ncopies.tube$qPCR.16S.copies.ul, apply(ncopies.tube[,6:dim(ncopies.tube)[2]], 1, sum))

  #Melt tube-level 16S data into long format by tube, rep, tmt:
    ncopies.tube.melted <- melt(data=ncopies.tube, id.vars=c("tube", "rep", "tmt"), measure.vars=as.character(1:364), variable.name="taxon", value.name="copies")

  #Merge with taxa data (not including the 'code column') and reorder data frame by taxon and tube (rep & treatment):
    ncopies.tube.melted <- merge(ncopies.tube.melted, taxa.id[,c(1,3:8)])
    ncopies.tube.melted <- ncopies.tube.melted[order(ncopies.tube.melted$taxon, ncopies.tube.melted$tube),]
    rownames(ncopies.tube.melted) <- 1:dim(ncopies.tube.melted)[1]

##########}__________________________________________________________________________________________________________


##########{___________Quality screening of the data: exclude replicates likely to have inadequate 16S data___________
      
  #Remove observations (fractions) where 16S copies were not measured:
    #First look at all the data and note that tubes #6 & #14 did not have any unmeasured fractions:
    tapply(data.melted$copies, INDEX=list(data.melted$tube, data.melted$tmt), function(x) sum(is.na(x)))
    #Collect those fractions where 16S copies were not measured to assess the proportion of total DNA represented in those fractions
    data.melted.no.16S <- data.melted[is.na(data.melted$copies),]
    data.melted <- data.melted[!is.na(data.melted$copies),]
    #Proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data:
    #(so long as these proportions are low, there shouldn't be a problem estimating total 16S copies per tube based on the sum of fractions with 16S copies)
    #(Note again that tubes #6 & #14 did not have any unmeasured fractions, therefore we need to create rows for these tubes below)
    table(data.melted.no.16S$tube, data.melted.no.16S$tmt)
    prop.DNA.missing <- tapply(data.melted.no.16S$DNA.percent.tube, INDEX=list(data.melted.no.16S$tube, data.melted.no.16S$taxon), sum)
    prop.DNA.missing <- rbind(prop.DNA.missing[1:5,], rep(0, dim(prop.DNA.missing)[2]), prop.DNA.missing[6:12,], rep(0, dim(prop.DNA.missing)[2]), prop.DNA.missing[13,])
    dimnames(prop.DNA.missing)[[1]][c(6,14:15)] <- c("6", "14", "15")
    #Look at the proportion of DNA (for each tube and taxon) that was in fractions lacking 16S copy data
    #remember, there is no taxon-level variation (because DNA is quantified in bulk); therefore look at the values per tube across all taxa:
    apply(prop.DNA.missing, 1, max)
    tube.key
    #For all tubes except 5 & 9 & 15 (16O-rep2 & 18O-rep3 & 18O-rep5), there is ≤1% of total DNA in fractions that lack 16S data, indicating that for those tubes, the sum of 16S copies across all fractions should adequately represent tube-level 16S abundances
    #Tube 5 (16O-rep2) has 17% of total DNA in missing 16S fractions
    #Tube 9 (18O-rep3) has 10% of total DNA in missing 16S fractions
    #Tube 15 (18O-rep5) has 24% of total DNA in missing 16S fractions
    #(Note that tubes 1,4,7,10,13 are the Time0 treatments and lack 16S copy data only because individual fractions were not sequenced)

##########}__________________________________________________________________________________________________________


#BASED ON THE ABOVE ANALYSIS, DROP TUBES 9 AND 15 (18O-REP3 & 18O-REP5) FROM FURTHER ANALYSIS:
  data.melted <- data.melted[!is.element(data.melted$tube, c(9,15)),]
  #(reorder data frame by taxon, tube (rep & treatment), and fraction)
  data.melted <- data.melted[order(data.melted$taxon, data.melted$tube, data.melted$fraction),]
  rownames(data.melted) <- 1:dim(data.melted)[1]





Exclude 3 or 2 or 0?  Will have to filter differently.  Should probably really do paired bootstrapping in qSIP and in pop calcs (need to link the two for that) because total copies per tube seem to vary mostly among reps, not independently among tubes or isotope treatments.
Prioritizing: do paired bootstrapping later, after initial draft (or possibly after reviews).
(for paired bootstrapping, do not exclude any reps based on inadequate 16S data, and filter rare taxa such that it has to occur in at least 3 tubes of each treatment and after meeting that criterion, then it must also occur in all 3 tmts within a rep; if not, it is filtered out
Screen: 0 (5 18O, 5 16O)
        2 (4 18O, 4 16O)
        3 (3 180, 4 16O)

(want to have a taxon in at least 3 reps of each treatment)       
Filter: 0  (13of15 OR 9of15)  must be in 13 of 15 total tubes  OR  must be in ≥3 reps of each treatment
        2  (11of13 OR 9or10of13)  must be in 11 of 13 remaining tubes  OR  must be in ≥3 of the 4 remaining 18O reps; in ≥3 of the 4 remaining 16O reps; in ≥3or4 of the 5 Time0 reps
        3  (13of15 OR 9of15)  must be in all 3 remaining 18O reps; in ≥3 of the 4 remaining 16O reps; in ≥3or4 of the 5 Time0 reps
      
First, let's just try the criterion that a taxon must occur in at least 3 reps of each treatment.  This is the simplest, most straightforward, and can be implemented the same way for all three screening options.  If it works, great.  If not, then I'll revisit.





















#Import raw data & save taxon names to create a dataframe of taxonomic codes and data:
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/TM_qSIP_data_2014_12_03.txt", header=T, sep="\t", stringsAsFactors=T)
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
    data.T0 <- read.table("qSIP_data/TM_qSIP_T0_Data_redo_2015_04_30.txt", header=T, sep="\t", stringsAsFactors=T, colClasses=c("numeric","factor",rep("numeric",367)))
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




##########{___________Calculate birth, death, and net growth and flux rates__________________________________________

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

##########}__________________________________________________________________________________________________________




#Save workspace:
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/TM_01/.RData", envir=.GlobalEnv)



