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


#Isolate soil extraction data & calculate mass of soil in each tube:
  Sdat <- read.table("qSIP_data/TM_SoilExtractionData.txt", header=TRUE, sep="\t")
  #Assign tube numbers in same way as was done above for full data set:
  tube.key <- gsub(pattern="(.*)\\-(\\d+)", replacement="\\2\\.\\1", x=Sdat$sample, perl=TRUE)
  Sdat$tube <- as.numeric(factor(tube.key))
  Sdat$g.soil.check <- Sdat$total.ng.DNA / Sdat$ng.DNA.g.soil
  Sdat$g.soil - Sdat$g.soil.check
  summary(Sdat)
  Sdat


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
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 104 in treatment '1_C_16O'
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
  #Note that the 'message' in the output of most of the functions warns if a taxon was not detected in a tube(s) (as was the case for taxon 74):
    T74T1 <- data.melted[data.melted$taxon==74 & data.melted$tmt=="16O",]
    T74T1.boot.out <- boot.WAD.func(X=T74T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T74T1.boot.out
    T74T2 <- data.melted[data.melted$taxon==74 & data.melted$tmt=="18O",]
    T74T2.boot.out <- boot.WAD.func(X=T74T2, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T74T2.boot.out
    T74T1v2.out <- boot.diff.wad(T74T1, T74T2, vars=c("density.g.ml", "copies", "tube", "tmt"), CI=0.90, draws=1000, tailed.test=1)
    T74T1v2.out


#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       set prop.O.from.water=0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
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





















#Calculate net intrinsic rates of increase (growth) for each taxon over the incubation period:


  boot.pop <- function(X, vars=c("copies", "tube"), CI=0.90, draws=1000){

    # Create dataframe of only abundance and rep: 
    test.data <- data.frame(N=X[,vars[1]], rep=factor(X[,vars[2]]))

    # Pull out observed abundance for each rep:
    obs.N <- data.frame(matrix(nrow=length(levels(test.data$rep)), ncol=2))
    names(obs.N) <- c("copies", "rep")
    for (r in 1:length(levels(test.data$rep))){
      obs.N$rep[r] <- levels(test.data$rep)[r]
      obs.N$copies[r] <- test.data$N[test.data$rep == levels(test.data$rep)[r]]
    }
    obs.N$rep <- factor(obs.N$rep)

    # Bootstrapping: Calculate a bootstrap vector of mean abundance across reps:
    boot.N <- numeric()
    for (i in 1:draws){
      boot.N[i] <- mean(sample(obs.N$copies, dim(obs.N)[1], replace=TRUE), na.rm=T)
    }
    boot.N.CI <- quantile(boot.N, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)

    reps.NAs <- obs.N$rep[is.na(obs.N$copies) | obs.N$copies == 0]
    if (length(reps.NAs) == 0){
      message <- "none"
    }
    else  message <- paste("Warning: no occurrences in rep ", paste(reps.NAs, collapse=" & "), sep="")

    return(list(boot.N=boot.N, obs.N=obs.N, obs.N.mean=mean(obs.N$copies, na.rm=T), boot.N.mean=mean(boot.N, na.rm=T), boot.N.median=median(boot.N, na.rm=T), boot.N.CI=boot.N.CI, message=message))
  }


  T74T0.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="Time0",]
  T74T0.tube.copies.out <- boot.pop(X=T74T0.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
  T74T0.tube.copies.out
  T74T1.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="16O",]
  T74T1.tube.copies.out <- boot.pop(X=T74T1.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
  T74T1.tube.copies.out
  T74T2.tube <- ncopies.tube.melted[ncopies.tube.melted$taxon==74 & ncopies.tube.melted$tmt=="18O",]
  T74T2.tube.copies.out <- boot.pop(X=T74T2.tube, vars=c("copies", "tube"), CI=0.90, draws=1000)
  T74T2.tube.copies.out
  T74T12.tube.copies.out <- boot.pop(X=rbind(T74T1.tube, T74T2.tube), vars=c("copies", "tube"), CI=0.90, draws=1000)
  T74T12.tube.copies.out


  boot.TUBE.pop <- function(X, M.soil, vars=c("copies", "tube", "g.soil"), v.frac, CI=0.90, draws=1000){

    # Create dataframe of only abundance and rep: 
    test.data <- data.frame(N=X[,vars[1]], rep=factor(X[,vars[2]]))

    # Calculate observed abundance, total 16S copies, and mass of soil for each rep:
    obs.N <- data.frame(matrix(nrow=length(levels(factor(test.data$rep))), ncol=4))
    names(obs.N) <- c("copies", "tot.copies", "g.soil", "rep")
    for (r in 1:length(levels(test.data$rep))){
      obs.N$rep[r] <- levels(test.data$rep)[r]
      obs.N$copies[r] <- test.data$N[test.data$rep == levels(test.data$rep)[r]]
      obs.N$tot.copies[r] <- test.data$N[test.data$rep == levels(test.data$rep)[r]]*v.frac
      obs.N$g.soil[r] <- M.soil[M.soil[,vars[2]] == levels(test.data$rep)[r], vars[3]]
    }
    obs.N$rep <- factor(obs.N$rep)

    # Bootstrapping: Calculate a bootstrap vector of mean WADs across reps along with total 16S copies & mass of soil:
    boot.N <- numeric()
    boot.tot.copies <- boot.g.soil <- matrix(nrow=draws, ncol=dim(obs.N)[1])
    for (i in 1:draws){
      indices <- sample(1:dim(obs.N)[1], dim(obs.N)[1], replace=TRUE)
      boot.N[i] <- mean(obs.N$copies[indices], na.rm=T)
      boot.tot.copies[i,] <- obs.N$tot.copies[indices]
      boot.g.soil[i,] <- obs.N$g.soil[indices]
    }
    boot.N.CI <- quantile(boot.N, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
  
    reps.NAs <- obs.N$rep[is.na(obs.N$copies) | obs.N$copies == 0]
    if (length(reps.NAs) == 0){
      message <- "none"
    }
    else  message <- paste("Warning: no occurrences in rep ", paste(reps.NAs, collapse=" & "), sep="")

    return(list(boot.tot.copies=boot.tot.copies, 
                boot.g.soil=boot.g.soil, 
                boot.N=boot.N, 
                obs.N=obs.N, 
                obs.N.mean=mean(obs.N$copies, na.rm=T), 
                boot.N.mean=mean(boot.N, na.rm=T), 
                boot.N.median=median(boot.N, na.rm=T), 
                boot.N.CI=boot.N.CI, 
                message=message))
  }


  T74T0.tube.copies.out <- boot.TUBE.pop(X=T74T0.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
  T74T0.tube.copies.out
  T74T1.tube.copies.out <- boot.TUBE.pop(X=T74T1.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
  T74T1.tube.copies.out
  T74T2.tube.copies.out <- boot.TUBE.pop(X=T74T2.tube, M.soil=Sdat, vars=c("copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
  T74T2.tube.copies.out
  T74T12.tube.copies.out <- boot.TUBE.pop(X=rbind(T74T1.tube, T74T2.tube), M.soil=Sdat, vars=c("copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
  T74T12.tube.copies.out


  comparison.message.pop <- function(T0, Tt, boot.out.T0, boot.out.Tt, var="trt.code"){
    g1.reps.NAs <- boot.out.T0$obs.N$rep[is.na(boot.out.T0$obs.N$copies) | boot.out.T0$obs.N$copies == 0]
    g2.reps.NAs <- boot.out.Tt$obs.N$rep[is.na(boot.out.Tt$obs.N$copies) | boot.out.Tt$obs.N$copies == 0]

    if (length(c(g1.reps.NAs, g2.reps.NAs)) == 0){
      message <- "none"
    }
    else if (length(g1.reps.NAs) != 0 & length(g2.reps.NAs) == 0){
      message <- paste("Warning: no occurrences in rep ", paste(g1.reps.NAs, collapse=" & "), " (", paste(unique(T0[,var]), collapse="/"), ")", sep="")
    }
    else if (length(g1.reps.NAs) == 0 & length(g2.reps.NAs) != 0){
      message <- paste("Warning: no occurrences in rep ", paste(g2.reps.NAs, collapse=" & "), " (", paste(unique(Tt[,var]), collapse="/"), ")", sep="")
    }
    else  message <- paste("Warning: no occurrences in rep ", paste(g1.reps.NAs, collapse=" & "), " (", paste(unique(T0[,var]), collapse="/"), ") and rep ", paste(g2.reps.NAs, collapse=" & "), " (", paste(unique(Tt[,var]), collapse="/"), ")", sep="")
    message
  }


  comparison.message.pop(T0=T74T0.tube, Tt=T74T2.tube, boot.out.T0=T74T0.tube.copies.out, boot.out.Tt=T74T2.tube.copies.out, var="tmt")
  comparison.message.pop(T0=T74T0.tube, Tt=rbind(T74T1.tube, T74T2.tube), boot.out.T0=T74T0.tube.copies.out, boot.out.Tt=T74T12.tube.copies.out, var="tmt")


  r.calc.pop <- function(T0, Tt, boot.out.T0, boot.out.Tt, days, var="trt.code", growth.model="exponential", CI=0.90){

    if (growth.model=="linear"){                                         #if growth.model is "linear", calculate r using a linear growth model
      obs.r <- (boot.out.Tt$obs.N.mean)-(boot.out.T0$obs.N.mean)/days
      boot.r <- (boot.out.Tt$boot.N)-(boot.out.T0$boot.N)/days
    }
    else if (growth.model=="exponential"){                              #if growth.model is "exponential", calculate r using an exponential growth model
      obs.r <- log((boot.out.Tt$obs.N.mean)/(boot.out.T0$obs.N.mean))/days
      boot.r <- log((boot.out.Tt$boot.N)/(boot.out.T0$boot.N))/days
    }
    else {                                                              #if the growth.model is anything else, print an error message
      stop(paste("Error: unable to calculate r for the specified growth model '", growth.model, "'", sep=""))
    }
    boot.r.CI <- quantile(boot.r, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)

    message <- comparison.message.pop(T0=T0, Tt=Tt, boot.out.T0=boot.out.T0, boot.out.Tt=boot.out.Tt, var=var)

    # Collect all output into a list:
     return(list(boot.r=boot.r, 
                 obs.r=obs.r, 
                 boot.r.mean=mean(boot.r, na.rm=T), 
                 boot.r.median=median(boot.r, na.rm=T), 
                 boot.r.CI=boot.r.CI, 
                 message=message)) 
  }


  r.calc.pop(T0=T74T0.tube, Tt=T74T2.tube, boot.out.T0=T74T0.tube.copies.out, boot.out.Tt=T74T2.tube.copies.out, days=10, var="tmt", growth.model="exponential", CI=0.90)


  f.calc.pop <- function(T0, Tt, boot.out.T0, boot.out.Tt, days, var="trt.code", growth.model="exponential", copies.cell=6, pgC.cell=0.1, CI=0.90){

    if (growth.model=="linear"){                                         #if growth.model is "linear", calculate r using a linear growth model
      obs.r <- (boot.out.Tt$obs.N.mean)-(boot.out.T0$obs.N.mean)/days
      boot.r <- (boot.out.Tt$boot.N)-(boot.out.T0$boot.N)/days
    }
    else if (growth.model=="exponential"){                              #if growth.model is "exponential", calculate r using an exponential growth model
      obs.r <- log((boot.out.Tt$obs.N.mean)/(boot.out.T0$obs.N.mean))/days
      boot.r <- log((boot.out.Tt$boot.N)/(boot.out.T0$boot.N))/days
    }
    else {                                                              #if the growth.model is anything else, print an error message
      stop(paste("Error: unable to calculate r for the specified growth model '", growth.model, "'", sep=""))
    }

    obs.copies.soil <- mean(c(boot.out.T0$obs.N$tot.copies/boot.out.T0$obs.N$g.soil, boot.out.Tt$obs.N$tot.copies/boot.out.Tt$obs.N$g.soil), na.rm=T)
    boot.copies.soil <- apply(cbind(boot.out.T0$boot.tot.copies/boot.out.T0$boot.g.soil, boot.out.Tt$boot.tot.copies/boot.out.Tt$boot.g.soil), 1, mean, na.rm=T)

    obs.f <- obs.r * obs.copies.soil * (1/copies.cell) * pgC.cell
    boot.f <- boot.r * boot.copies.soil * (1/copies.cell) * pgC.cell
    boot.f.CI <- quantile(boot.f, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)

    message <- comparison.message.pop(T0=T0, Tt=Tt, boot.out.T0=boot.out.T0, boot.out.Tt=boot.out.Tt, var=var)

    # Collect all output into a list:
     return(list(boot.f=boot.f, 
                 obs.f=obs.f, 
                 boot.f.mean=mean(boot.f, na.rm=T), 
                 boot.f.median=median(boot.f, na.rm=T), 
                 boot.f.CI=boot.f.CI, 
                 message=message)) 
  }


  f.calc.pop(T0=T74T0.tube, Tt=T74T2.tube, boot.out.T0=T74T0.tube.copies.out, boot.out.Tt=T74T2.tube.copies.out, days=10, var="tmt", growth.model="exponential", copies.cell=6, pgC.cell=0.1, CI=0.90)


  boot.r.pop <- function(T0, Tt, days, vars=c("copies", "tube", "trt.code"), growth.model="exponential", CI=0.90, draws=1000){
    group1 <- boot.pop(X=T0, vars=vars[1:2], CI=CI, draws=draws)
    group2 <- boot.pop(X=Tt, vars=vars[1:2], CI=CI, draws=draws)

    r.out <- r.calc.pop(T0=T0, Tt=Tt, boot.out.T0=group1, boot.out.Tt=group2, days=days, var=vars[3], growth.model=growth.model, CI=CI)
    r.out
  }


  T74T0v1.r.out <- boot.r.pop(T0=T74T0.tube, Tt=T74T1.tube, days=10, vars=c("copies", "tube", "tmt"), growth.model="exponential", CI=0.90, draws=1000)
  T74T0v1.r.out
  T74T0v2.r.out <- boot.r.pop(T0=T74T0.tube, Tt=T74T2.tube, days=10, vars=c("copies", "tube", "tmt"), growth.model="exponential", CI=0.90, draws=1000)
  T74T0v2.r.out
  T74T0v12.r.out <- boot.r.pop(T0=T74T0.tube, Tt=rbind(T74T1.tube, T74T2.tube), days=10, vars=c("copies", "tube", "tmt"), growth.model="exponential", CI=0.90, draws=1000)
  T74T0v12.r.out

  
  boot.f.pop <- function(T0, Tt, M.soil, days, vars=c("copies", "tube", "trt.code", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000){
    group1 <- boot.TUBE.pop(X=T0, M.soil=M.soil, vars=vars[c(1:2,4)], v.frac=v.frac, CI=CI, draws=draws)
    group2 <- boot.TUBE.pop(X=Tt, M.soil=M.soil, vars=vars[c(1:2,4)], v.frac=v.frac, CI=CI, draws=draws)

    f.out <- f.calc.pop(T0=T0, Tt=Tt, boot.out.T0=group1, boot.out.Tt=group2, days=days, var=vars[3], growth.model=growth.model, copies.cell=copies.cell, pgC.cell=pgC.cell, CI=CI)
    f.out
  }


  T74T0v1.f.out <- boot.f.pop(T0=T74T0.tube, Tt=T74T1.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
  T74T0v1.f.out
  T74T0v2.f.out <- boot.f.pop(T0=T74T0.tube, Tt=T74T2.tube, M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
  T74T0v2.f.out
  T74T0v12.f.out <- boot.f.pop(T0=T74T0.tube, Tt=rbind(T74T1.tube, T74T2.tube), M.soil=Sdat, days=10, vars=c("copies", "tube", "tmt", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
  T74T0v12.f.out
    
    
  all.taxa.calcs.pop <- function(X.all, comparisons, M.soil, vars=c("taxon", "copies", "tube", "trt.code", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000){
    #Create an empty data frame for the output:
    info <- data.frame(matrix(nrow=0, ncol=15))
  
    #Create empty data frames for the bootstrapped net C flux and bootstrapped net growth rate outputs:
    net.C.flux.boots <- net.r.boots <- data.frame(matrix(nrow=0, ncol=draws+4))

    #Establish the the number of comparisons and the number of taxa:
    N.comparisons <- length(levels(factor(comparisons$comparisonID)))
    N.taxa <- length(levels(X.all[,vars[1]]))

    #Establish the treatment groups and number of unique treatment groups for the T0 and Tt designations across all comparisons:
    group.t.list <- group.0.list <- list(NULL)
    group.desig <- data.frame(group.code.0=character(N.comparisons), group.code.t=character(N.comparisons), stringsAsFactors=FALSE)
    for (c in 1:N.comparisons){  #for each comparison...
      m0 <- gregexpr(pattern="([[:space:]]*(,|;)[[:space:]]*)|([[:space:]]+)", comparisons$trt.code.0[c], perl=TRUE)
      mt <- gregexpr(pattern="([[:space:]]*(,|;)[[:space:]]*)|([[:space:]]+)", comparisons$trt.code.t[c], perl=TRUE)
      group.0.list[[c]] <- sort(unlist(regmatches(comparisons$trt.code.0[c], m0, invert=TRUE)))
      group.t.list[[c]] <- sort(unlist(regmatches(comparisons$trt.code.t[c], mt, invert=TRUE)))
      group.desig$group.code.0[c] <- names(group.0.list)[[c]] <- paste(group.0.list[[c]], collapse=".")
      group.desig$group.code.t[c] <- names(group.t.list)[[c]] <- paste(group.t.list[[c]], collapse=".")
    }
    groups.list <- c(group.0.list, group.t.list)
    groups <- levels(factor(as.character(unlist(c(group.desig)))))
    N.groups <- length(groups)

    #Establish the treatments and the total number of treatments:
    treatments <- levels(factor(unlist(c(group.0.list, group.t.list))))
    N.treatments <- length(treatments)

    #Create a dataframe for building a key that relates treatment codes to the names of treatments used in the output lists:
    GROUPID <- data.frame(group.mat.name=character(N.groups), group.code=character(N.groups), trt.codes=character(N.groups), stringsAsFactors=FALSE)
    GROUPID_comparisons <- data.frame(matrix(NA, nrow=N.groups, ncol=N.comparisons))
    names(GROUPID_comparisons) <- paste("comparison", seq(1, N.comparisons, 1), sep="")
    GROUPID <- data.frame(GROUPID, GROUPID_comparisons)
  
    for (p in 1:N.groups){
      #Calculate the number of reps over which to resample - for each group:
      test.data <- X.all[X.all[,vars[4]] %in% groups.list[[groups[p]]],]
      N.reps <- length(levels(factor(test.data[,vars[3]])))

      #Calculate bootstrap vectors of the resampled indices by which to calculate mean abundances and mass of soil across reps:
      group.indices <- matrix(nrow=draws, ncol=N.reps)
      for (h in 1:draws){
        group.indices[h,] <- sample(1:N.reps, N.reps, replace=TRUE)
      }
    
      #Name the matrix for the current treatment:
      assign(paste("GROUP_", as.character(groups[p]), sep=""), group.indices)
      #Write the current group code (and treatment codes) and the name of the group used in the output matrix to the 'key' dataframe:
      GROUPID$group.mat.name[p] <- paste("GROUP_", as.character(groups[p]), sep="")
      GROUPID$group.code[p] <- as.character(groups[p])
      GROUPID$trt.codes[p] <- paste(groups.list[[groups[p]]], collapse="; ")
      
      #Define the T0 and Tt treatment designations associated with each comparison:
      for (c in 1:N.comparisons){  #for each comparison...
        if (names(group.0.list)[c] %in% groups[p]){
          GROUPID[p, 3+c] <- "T0"
        }
        if (names(group.t.list)[c] %in% groups[p]){  
          GROUPID[p, 3+c] <- "Tt"
        }
      }
    }
    #Convert columns in the GROUPID 'key' dataframe to factor:
    GROUPID <- data.frame(unclass(GROUPID))
  
    for (c in 1:N.comparisons){  #for each comparison...
      #Get the duration of the incubation period for the current comparison:
      days <- comparisons$days[c]

      #Get the names of the matrices of resampled indices for the 'T0' and 'Tt' groups:
      mat.name.T0 <- as.character(GROUPID$group.mat.name[GROUPID[,3+c] == "T0" & !is.na(GROUPID[,3+c])])
      mat.name.Tt <-  as.character(GROUPID$group.mat.name[GROUPID[,3+c] == "Tt" & !is.na(GROUPID[,3+c])])

      #Reference the bootstrap samples created above to do the qPCR calculations:
      for (i in 1:N.taxa){  #for each taxon...

        #Subset the data by taxon:
        T0 <- X.all[X.all[,vars[1]]==levels(X.all[,vars[1]])[i] & X.all[,vars[4]] %in% group.0.list[[c]],]
        Tt <- X.all[X.all[,vars[1]]==levels(X.all[,vars[1]])[i] & X.all[,vars[4]] %in% group.t.list[[c]],]

        #First, for the T0 group:
          #Calculate observed abundance, total 16S copies, and mass of soil for each rep:
          obs.N <- data.frame(matrix(nrow=length(levels(factor(T0[,vars[3]]))), ncol=4))
          names(obs.N) <- c("copies", "tot.copies", "g.soil", "rep")
          for (g in 1:length(levels(factor(T0[,vars[3]])))){
            obs.N$rep[g] <- levels(factor(T0[,vars[3]]))[g]
            obs.N$copies[g] <- T0[T0[,vars[3]]==levels(factor(T0[,vars[3]]))[g], vars[2]]
            obs.N$tot.copies[g] <- T0[T0[,vars[3]]==levels(factor(T0[,vars[3]]))[g], vars[2]]*v.frac
            obs.N$g.soil[g] <- M.soil[M.soil[,vars[3]] == levels(factor(T0[,vars[3]]))[g], vars[5]]
          }
          obs.N$rep <- factor(obs.N$rep)
    
          #Calculate a bootstrap vector of mean abundance across reps along with total 16S copies & mass of soil:
          resampled.tot.copies <- matrix(obs.N$tot.copies[eval(parse(text=mat.name.T0))], nrow=draws, ncol=dim(obs.N)[1])
          resampled.g.soil <- matrix(obs.N$g.soil[eval(parse(text=mat.name.T0))], nrow=draws, ncol=dim(obs.N)[1])
          resampled.copies <- matrix(obs.N$copies[eval(parse(text=mat.name.T0))], nrow=draws, ncol=dim(obs.N)[1])
          boot.N <- apply(resampled.copies, 1, mean, na.rm=T)
    
          boot.out.T0 <- list(
                              boot.tot.copies = resampled.tot.copies,
                              boot.g.soil = resampled.g.soil,
                              boot.N = boot.N,
                              obs.N = obs.N,
                              obs.N.mean = mean(obs.N$copies, na.rm=T), 
                              boot.N.mean=mean(boot.N, na.rm=T), 
                              boot.N.median=median(boot.N, na.rm=T), 
                              boot.N.CI=quantile(boot.N, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
          )

        #Next, for the Tt group:
          #Calculate observed abundance, total 16S copies, and mass of soil for each rep:
          obs.N <- data.frame(matrix(nrow=length(levels(factor(Tt[,vars[3]]))), ncol=4))
          names(obs.N) <- c("copies", "tot.copies", "g.soil", "rep")
          for (g in 1:length(levels(factor(Tt[,vars[3]])))){
            obs.N$rep[g] <- levels(factor(Tt[,vars[3]]))[g]
            obs.N$copies[g] <- Tt[Tt[,vars[3]]==levels(factor(Tt[,vars[3]]))[g], vars[2]]
            obs.N$tot.copies[g] <- Tt[Tt[,vars[3]]==levels(factor(Tt[,vars[3]]))[g], vars[2]]*v.frac
            obs.N$g.soil[g] <- M.soil[M.soil[,vars[3]] == levels(factor(Tt[,vars[3]]))[g], vars[5]]
          }
          obs.N$rep <- factor(obs.N$rep)
  
          #Calculate a bootstrap vector of mean abundance across reps along with total 16S copies & mass of soil:
          resampled.tot.copies <- matrix(obs.N$tot.copies[eval(parse(text=mat.name.Tt))], nrow=draws, ncol=dim(obs.N)[1])
          resampled.g.soil <- matrix(obs.N$g.soil[eval(parse(text=mat.name.Tt))], nrow=draws, ncol=dim(obs.N)[1])
          resampled.copies <- matrix(obs.N$copies[eval(parse(text=mat.name.Tt))], nrow=draws, ncol=dim(obs.N)[1])
          boot.N <- apply(resampled.copies, 1, mean, na.rm=T)
  
          boot.out.Tt <- list(
                              boot.tot.copies = resampled.tot.copies,
                              boot.g.soil = resampled.g.soil,
                              boot.N = boot.N,
                              obs.N = obs.N,
                              obs.N.mean = mean(obs.N$copies, na.rm=T), 
                              boot.N.mean=mean(boot.N, na.rm=T), 
                              boot.N.median=median(boot.N, na.rm=T), 
                              boot.N.CI=quantile(boot.N, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
          )

        #Calculate the appropriate output values:
        r.out <- r.calc.pop(T0=T0, Tt=Tt, boot.out.T0=boot.out.T0, boot.out.Tt=boot.out.Tt, days=days, var=vars[4], growth.model=growth.model, CI=CI)
        f.out <- f.calc.pop(T0=T0, Tt=Tt, boot.out.T0=boot.out.T0, boot.out.Tt=boot.out.Tt, days=days, var=vars[4], growth.model=growth.model, copies.cell=copies.cell, pgC.cell=pgC.cell, CI=CI)

        #Write the vector of bootstrapped net C fluxes and bootstrapped net growth rates to output dataframes to enable downstream calculations:
        net.f.to.add <- net.r.to.add <- data.frame(matrix(nrow=1, ncol=draws+4))
        net.f.to.add[1] <- net.r.to.add[1] <- levels(X.all[,vars[1]])[i]
        net.f.to.add[2] <- net.r.to.add[2] <- as.character(comparisons$comparisonID[c])
        net.f.to.add[3] <- net.r.to.add[3] <- as.character(GROUPID$group.code[GROUPID[,3+c] == "T0" & !is.na(GROUPID[,3+c])])
        net.f.to.add[4] <- net.r.to.add[4] <- as.character(GROUPID$group.code[GROUPID[,3+c] == "Tt" & !is.na(GROUPID[,3+c])])
        net.r.to.add[5:dim(net.r.to.add)[2]] <- r.out$boot.r
        net.f.to.add[5:dim(net.f.to.add)[2]] <- f.out$boot.f
        names(net.r.to.add) <- c("taxonID", "comparisonID", "group.code.0", "group.code.t", paste("net.r", 1:draws, sep=""))
        names(net.f.to.add) <- c("taxonID", "comparisonID", "group.code.0", "group.code.t", paste("net.f", 1:draws, sep=""))
      
        net.r.boots <- rbind(net.r.boots, net.r.to.add)
        net.C.flux.boots <- rbind(net.C.flux.boots, net.f.to.add)

        #Write the appropriate output values for the current taxon-comparison to a data frame:
        info.to.add <- data.frame(
                          taxonID=levels(X.all[,vars[1]])[i],
                          comparisonID=as.character(comparisons$comparisonID[c]),
                          group.code.0=as.character(GROUPID$group.code[GROUPID[,3+c] == "T0" & !is.na(GROUPID[,3+c])]),
                          group.code.t=as.character(GROUPID$group.code[GROUPID[,3+c] == "Tt" & !is.na(GROUPID[,3+c])]),
            
                          net.r.obs=r.out$obs.r,
                          net.r.boot.mean=r.out$boot.r.mean,
                          net.r.boot.median=r.out$boot.r.median,
                          net.r.boot.CI.L=as.numeric(r.out$boot.r.CI[1]),
                          net.r.boot.CI.U=as.numeric(r.out$boot.r.CI[2]),

                          net.f.obs=f.out$obs.f,
                          net.f.boot.mean=f.out$boot.f.mean,
                          net.f.boot.median=f.out$boot.f.median,
                          net.f.boot.CI.L=as.numeric(f.out$boot.f.CI[1]),
                          net.f.boot.CI.U=as.numeric(f.out$boot.f.CI[2]),
                        
                          message=r.out$message
        )
        info <- rbind(info, info.to.add)
      }
    }
    #Convert appropriate variables in 'net.C.flux.boots' and in 'net.r.boots' to factors:
    net.r.boots$taxonID <- factor(net.r.boots$taxonID)
    net.r.boots$comparisonID <- factor(net.r.boots$comparisonID)
    net.r.boots$group.code.0 <- factor(net.r.boots$group.code.0)
    net.r.boots$group.code.t <- factor(net.r.boots$group.code.t)
    net.C.flux.boots$taxonID <- factor(net.C.flux.boots$taxonID)
    net.C.flux.boots$comparisonID <- factor(net.C.flux.boots$comparisonID)
    net.C.flux.boots$group.code.0 <- factor(net.C.flux.boots$group.code.0)
    net.C.flux.boots$group.code.t <- factor(net.C.flux.boots$group.code.t)
    #Export the net C flux bootstrapped estimates and net growth rate bootstrapped estimates to a text file:
    dir.create(path=paste(getwd(), "/qSIP_output", sep=""), showWarnings=FALSE)
    write.table(net.r.boots, "qSIP_output/bootstrapped_r_net.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(net.C.flux.boots, "qSIP_output/bootstrapped_C_fluxes_net.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)

    #Convert appropriate variables in 'info' to factors:
    info$taxonID <- factor(info$taxonID)
    info$comparisonID <- factor(info$comparisonID)
    info$group.code.0 <- factor(info$group.code.0)
    info$group.code.t <- factor(info$group.code.t)
    return(info) 
  }
  
  
  

  X.all=ncopies.tube.melted
  comparisons=TcompareTime0
  # comparisons=TcompareTime0_BH
  # comparisons=TcompareTime0_Test
  M.soil=Sdat
  vars=c("taxon", "copies", "tube", "tmt", "g.soil")
  growth.model="exponential"
  v.frac=50
  copies.cell=6
  pgC.cell=0.1
  CI=0.90
  draws=10
  
  
  #Run all net r & flux calculations (qPCR-based) for all taxa:
    #NOTES: the treatments for time t (day 10) abundances are both the 16O and 18O treatments ('Time0' is the only treatment used for time 0)
    #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
    #       using system.time calculates how long it took the function to run
    set.seed(100)
    system.time(all.comparisons.TM <- all.taxa.calcs.pop(X.all=ncopies.tube.melted, comparisons=TcompareTime0, M.soil=Sdat, vars=c("taxon", "copies", "tube", "tmt", "g.soil"), growth.model="exponential", v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000))
    summary(all.comparisons.TM)
    dim(all.comparisons.TM)


  #Look at the rows of the output that contain at least one 'Inf' value:
  all.comparisons.TM[apply(all.comparisons.TM[,5:14] == Inf & !is.na(all.comparisons.TM[,5:14]), 1, sum) > 0,] 
  #Look at the rows of the output that contain at least one 'NA' value:
  all.comparisons.TM[apply(is.na(all.comparisons.TM[,5:14]), 1, sum) > 0,] 
  
  
  
  
  
  
  
  
  
    #TURN THIS INTO A FUNCTION THAT PARALLELS 'r.calc' and/or 'boot.WAD.func'
  
                                    # net.r <- log((Nt)/(N0))/days
  

  
  draws <- 1000
  results.16O <- results.18O <- matrix(NA, nrow=draws, ncol=length(7:dim(ncopies.tube)[2]))
  for (b in 1:draws){
    mean(sample(, 5, replace=TRUE))
    
    index.T0 <- sample(c(1,4,7,10,13), 1, replace=TRUE)
    index.16O <- sample(c(2,5,8,11,14), 1, replace=TRUE)
    index.18O <- sample(c(3,6,9,12,15), 1, replace=TRUE)
    results.16O[b,] <- as.numeric(log(ncopies.tube[index.16O, 7:dim(ncopies.tube)[2]] / ncopies.tube[index.T0, 7:dim(ncopies.tube)[2]]) / 7)
    results.18O[b,] <- as.numeric(log(ncopies.tube[index.18O, 7:dim(ncopies.tube)[2]] / ncopies.tube[index.T0, 7:dim(ncopies.tube)[2]]) / 7)
  }
  
  summ <- data.frame(matrix(NA, nrow=dim(results.16O)[2], ncol=7))
  names(summ) <- c("taxon.id", "net.r.16O", "net.r.16O_L", "net.r.16O_U", "net.r.18O", "net.r.18O_L", "net.r.18O_U")
  
  summ$taxon.id <- as.numeric(names(ncopies.tube)[7:dim(ncopies.tube)[2]])

  summ$net.r.16O <- apply(results.16O, 2, median, na.rm=TRUE)
  summ$net.r.16O_L <- apply(results.16O, 2, quantile, probs=0.05, na.rm=TRUE)
  summ$net.r.16O_U <- apply(results.16O, 2, quantile, probs=0.95, na.rm=TRUE)
  
  summ$net.r.18O <- apply(results.18O, 2, median, na.rm=TRUE)
  summ$net.r.18O_L <- apply(results.18O, 2, quantile, probs=0.05, na.rm=TRUE)
  summ$net.r.18O_U <- apply(results.18O, 2, quantile, probs=0.95, na.rm=TRUE)

  par(mfrow=c(1,2))
  plot(x=summ$taxon.id, y=summ$net.r.16O, pch=21, col="black", bg="black", ylim=c(-1,2))
  arrows(x0=summ$taxon.id, y0=summ$net.r.16O_L, x1=summ$taxon.id, y1=summ$net.r.16O_U, length=0.05, angle=90, code=3, col="black")
  plot(x=summ$taxon.id, y=summ$net.r.18O, pch=21, col="red", bg="red", ylim=c(-1,2))
  arrows(x0=summ$taxon.id, y0=summ$net.r.18O_L, x1=summ$taxon.id, y1=summ$net.r.18O_U, length=0.05, angle=90, code=3, col="red")
  par(mfrow=c(1,1))



















