# This code creates taxon-specific denisty curves for a given treatment (for Theresa's data):


graphics.off()	#close all graphics windows


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  library(VennDiagram)
  source("qSIP_repo/sample.vec.R")                      #sample.vec
  source("qSIP_repo/WAD.func.R")                        #WAD.func
  source("qSIP_repo/fit.norm.func.R")                   #fit.norm.func
  source("qSIP_repo/boot.WAD.func.R")                   #boot.WAD.func
  source("qSIP_repo/diff.wad.calc.R")                   #diff.wad.calc
  source("qSIP_repo/boot.diff.wad.R")                   #boot.diff.wad
  source("qSIP_repo/MW.calc.R")                         #MW.calc
  source("qSIP_repo/MW.calc.Schildkraut.R")             #MW.calc.Schildkraut
  source("qSIP_repo/comparison.message.R")              #comparison.message
  source("qSIP_repo/ape.calc.R")                        #ape.calc
  source("qSIP_repo/boot.diff.ape.R")                   #boot.diff.ape
  source("qSIP_repo/r.calc.R")                          #r.calc
  source("qSIP_repo/boot.diff.r.R")                     #boot.diff.r
  source("qSIP_repo/boot.TUBE.func.R")                  #boot.TUBE.func
  source("qSIP_repo/f.calc.R")                          #f.calc
  source("qSIP_repo/boot.diff.f.R")                     #boot.diff.f
  source("qSIP_repo/all.taxa.calcs.R")                  #all.taxa.calcs
  source("qSIP_repo/id.reps.R")                         #id.reps
  source("qSIP_repo/select.rep.R")                      #select.rep
  source("qSIP_repo/explore.filter.taxa.R")             #explore.filter.taxa
  source("qSIP_repo/filter.taxa.R")                     #filter.taxa
  source("qSIP_repo/explore.filter.fractions.taxa.R")   #explore.filter.fractions.taxa
  source("qSIP_repo/filter.fractions.taxa.R")           #filter.fractions.taxa  
  source("qSIP_repo/WAD.by.taxon.func.R")               #WAD.by.taxon.func
  source("qSIP_repo/SE.WAD.by.taxon.plot.R")            #SE.WAD.by.taxon.plot
  source("qSIP_repo/find.unlabeled.correction.R")       #find.unlabeled.correction
  source("qSIP_repo/find.labeled.correction.R")         #find.labeled.correction
  source("qSIP_repo/td.pos.resid.R")                    #td.pos.resid
  source("qSIP_repo/td.abs.resid.R")                    #td.abs.resid
  source("qSIP_repo/bu.abs.resid.R")                    #bu.abs.resid
  source("qSIP_repo/select.best.iteration.R")           #select.best.iteration
  source("qSIP_repo/find.labeled.correction.plot.R")    #find.labeled.correction.plot
  source("qSIP_repo/get.seq.taxa.nums.R")               #get.seq.taxa.nums
  source("qSIP_repo/add.lab.WAD.corr.summary.R")        #add.lab.WAD.corr.summary
  source("qSIP_repo/apply.unlabeled.correction.R")      #apply.unlabeled.correction
  source("qSIP_repo/apply.labeled.correction.R")        #apply.labeled.correction
  source("qSIP_repo/taxon.density.plots.R")             #taxon.density.plots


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
  #Calculate mass of soil represented by the DNA in each tube:
    Sdat$g.soil <- (Sdat$mean.qubit.ng.ul * Sdat$ul.used.to.make.800.ng) * (1/Sdat$total.ng.DNA) * (Sdat$g.soil.extracted)
    Sdat$g.soil - Sdat$g.soil.tube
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
  # 4) 'O12data'  OTU-level BIOM table (sample x taxon abundance table) with raw sequence counts; this dataset was filtered to remove singleton and doubleton OTUs; note that 15 samples (#121-132,147,149,178) from a separate experiment are included in this data file becasue they were sequenced in the same run; those samples are not in the mapping file; also because this data was not filtered at the 0.005% threshold, it contains 5 samples (#24,106,108,110,115) that do not appear in any of the 0.005%-filtered datasets because those samples had very few sequence reads and were therefore filtered out when the 0.005% threshold was applied
  # 5) 'O1data'  OTU-level BIOM table (sample x taxon abundance table) with raw sequence counts; this dataset was filtered to remove only singleton OTUs; note that 15 samples (#121-132,147,149,178) from a separate experiment are included in this data file becasue they were sequenced in the same run; those samples are not in the mapping file; also because this data was not filtered at the 0.005% threshold, it contains 5 samples (#24,106,108,110,115) that do not appear in any of the 0.005%-filtered datasets because those samples had very few sequence reads and were therefore filtered out when the 0.005% threshold was applied
  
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




#Make taxon-specific denisty curves:
taxon.density.plots(DATA=ncopies[ncopies$tmt != "Time0",], taxon.cols=17:380, vars=c("density.g.ml", "rep", "tmt"), filename="TM_all_taxa_density_curves", path="qSIP_output/Figures/", constant.y.axis=FALSE, pts=TRUE)



