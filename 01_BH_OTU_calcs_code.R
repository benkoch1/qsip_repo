# This code imports the BH OTU qSIP data sets and performs the basic calculations on the data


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


#Import raw data & taxomic information and format raw data for analysis:
  #Read in taxonomic information (currently represented as long column names in the raw data file)
    taxa.id <- read.table("qSIP_data/BH_OTU_taxa_id.txt", header=T, sep="\t", stringsAsFactors=T, na.strings="")
  #The OTU number serves as a unique identifier code for each taxon to the "taxa.id" data frame:
    
  #Read in raw data (skip header)
  #NOTE: this data is still in units of copies, not relative abundance
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/BH_OTU_qSIP_data.txt", header=F, sep="\t", stringsAsFactors=T)
  #Name columns; columns 7 and up are given the unique OTU identifier code for taxon to match that in the "taxa.id" data frame
  # (OTUs in the original data frame are in the same order as those in the imported taxa.id data frame)
    names(data)[1:6] <- c("SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number", "g.soil.extracted")
    names(data)[7:ncol(data)] <- taxa.id$taxon
    
  #Add a column for the sum of sequence abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,7:ncol(data)])

  #Calculate relative abundance of each OTU in each fraction:
    data.rel <- (1/data$sum.abundance)*data[,7:(ncol(data)-1)]
    data.rel <- cbind(data[,1:6], data.rel)  # add first 6 columns of data to data.rel

  #Add a column for the sum of proportional abundance of all taxa by fraction
    data.rel$sum.abundance <- rowSums(data.rel[,7:ncol(data.rel)])

  #Do not correct the proportional abundances of all taxa by scaling by their sum because all OTUs are included and they already sum to 1
    data.rel$sum.abundance[data.rel$sum.abundance != 1]

  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL
    ncopies <- data.rel$copy.number*data.rel[,7:(ncol(data.rel)-1)]
    ncopies <- cbind(data.rel[,1:6], ncopies)  # add first 6 columns of data to ncopies

  #Add tube ID to ncopies:
    #First, pull out the correct SampleID numbers from the obscure codings:
      SampleID1 <- ncopies$SampleID
      SampleID2 <- SampleID3 <- character(length(SampleID1))
      for (i in 1:length(SampleID1)){
        if (grepl(pattern="\\d+\\.\\d+\\..+", x=SampleID1[i], perl=TRUE)){
          temp <- as.numeric(gsub(pattern="(\\d+)\\.\\d+\\..+", replacement="\\1", x=SampleID1[i], perl=TRUE))
          if (temp > 36){
            SampleID2[i] <- gsub(pattern="\\d+\\.(\\d+\\..+)", replacement="\\1", x=SampleID1[i], perl=TRUE)
          }
          if (temp <= 36){
            SampleID2[i] <- gsub(pattern="(\\d+\\.)\\d+\\.(.+)", replacement="\\1\\2", x=SampleID1[i], perl=TRUE)
          }
        }
        else {
          SampleID2[i] <- as.character(SampleID1)[i]
        }
      }
      for (i in 1:length(SampleID2)){
        if (grepl(pattern="\\d+\\.2\\..+", x=SampleID2[i], perl=TRUE)){
          SampleID3[i] <- gsub(pattern="(\\d+\\.)2\\.(.+)", replacement="\\1\\2", x=SampleID2[i], perl=TRUE)
        }
        else {
          SampleID3[i] <- as.character(SampleID2)[i]
        }
      }
      for (i in 1:length(SampleID3)){
        temp1 <- gsub(pattern="(\\d+\\.)\\d+", replacement="\\1", x=SampleID3[i], perl=TRUE)
        temp2 <- as.numeric(gsub(pattern="\\d+\\.(\\d+)", replacement="\\1", x=SampleID3[i], perl=TRUE))
        if (!is.na(temp2) & temp2 >= 7 & temp2 < 10){
          SampleID3[i] <- paste(temp1, "0", temp2, sep="")
        }
      }
      SampleID.new <- data.frame(SampleID1=SampleID1, SampleID2=SampleID2, SampleID3=as.numeric(as.character(SampleID3)), ID3=as.numeric(as.character(SampleID3)))
      SampleID.new
    #Add the tube ID to ncopies:
      dotpos <- regexpr("\\.[^\\.]*$", SampleID.new$ID3)	# find ".", (number prior to "." is tube number)
      tube <- substr(SampleID.new$ID3, 1, dotpos-1)
      ncopies <- cbind(tube, ncopies)
      ncopies$SampleID <- factor(ncopies$SampleID)

  #Remove a duplicate sample to avoid introducing bias in calculating WAD:
    #according to Becky on Jan 29, 2015: "Looks like 5.20 (119.5.20) was just sequenced twice, but is the same sample, so either can be used"
    frac.5.20 <- t(ncopies[ncopies$SampleID %in% c("5.2", "119.5.20"),8:dim(ncopies)[2]])
    plot(log10(frac.5.20[,1]) ~ log10(frac.5.20[,2]))
    abline(a=0, b=1)
    #Arbitrarily decided to keep the second case of sample 5.20 (119.5.20):
    dev.off()
    dim(ncopies)
    ncopies <- ncopies[ncopies$SampleID != "5.2",]
    ncopies$SampleID <- factor(ncopies$SampleID)
    row.names(ncopies) <- 1:dim(ncopies)[1]
    dim(ncopies)
    dim(data.rel)
    data.rel <- data.rel[data.rel$SampleID != "5.2",]
    data.rel$SampleID <- factor(data.rel$SampleID)
    row.names(data.rel) <- 1:dim(data.rel)[1]
    dim(data.rel)

  #Pull out soil extraction data to get the mass of soil for each tube:
    Sdat <- data.frame(tube=numeric(length(levels(ncopies$tube))), g.soil=numeric(length(levels(ncopies$tube))))
    tapply(ncopies$g.soil.extracted, ncopies$tube, unique)
    Sdat$tube <- as.numeric(names(tapply(ncopies$g.soil.extracted, ncopies$tube, unique)))
    Sdat$g.soil <- as.numeric(tapply(ncopies$g.soil.extracted, ncopies$tube, unique))
    Sdat <- Sdat[order(Sdat$tube),]

  #Melt data into long format by tube, trt.code, DNA conc, density and copy number;
  #Do this for ncopies and for relative abundance. Merge these to into 1 masterfile: data.melted
    ncopies.melted <- melt(ncopies, id=c("tube","SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number"), measure.vars=names(ncopies)[8:dim(ncopies)[2]], variable.name="taxon", value.name="copies")
    rel.abundance.melted <- melt(data.rel, id=c("SampleID", "trt.code", "DNA.ng.ul", "density.g.ml", "copy.number"), measure.vars=names(data.rel)[7:(dim(data.rel)[2]-1)], variable.name="taxon", value.name="rel.abundance")
    data.melted <- merge(ncopies.melted, rel.abundance.melted)

  #Merge taxa data and reorder data frame by taxon and SampleID
    data.melted <- merge(data.melted, taxa.id)
    data.melted <- data.melted[order(data.melted$taxon, data.melted$SampleID),]


#Import soil extraction data & calculate mass of soil in each tube:
  #Soil data taxen from 'g.soil.extracted' above


#Import data frame containing the treatment comparisons to perform:
  Tcompare <- read.table("qSIP_data/BH_TreatmentComparisons1.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","factor","factor","character","numeric","character"))
  summary(Tcompare)
  Tcompare


#Some examples of how to use the functions:
  #Create a subset of the data containing only data for taxon 4479946 in tube 2 of treatment '1_C_16O'
    T4479946T1T2 <- data.melted[data.melted$taxon==4479946 & data.melted$trt.code=="1_C_16O" & data.melted$tube=="2",]
  #Calculate the weighted average density for taxon 4479946 in tube 2:
    T4479946T1T2.wad.out <- WAD.func(y=T4479946T1T2$copies, x=T4479946T1T2$density.g.ml)
    T4479946T1T2.wad.out
  #Create a subset of the data containing only data for taxon 4479946 in all tubes of treatment '1_C_16O'
    T4479946T1 <- data.melted[data.melted$taxon==4479946 & data.melted$trt.code=="1_C_16O",]
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 4479946 in treatment '1_C_16O'
    T4479946T1.boot.out <- boot.WAD.func(X=T4479946T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T4479946T1.boot.out
  #Create a subset of the data containing only data for taxon 4479946 in all tubes of treatment '1_C_18O'
    T4479946T2 <- data.melted[data.melted$taxon==4479946 & data.melted$trt.code=="1_C_18O",]
  #Calculate the difference in weighted average density (with bootstrapped estimates of uncertainty) between the '1_C_18O' and '1_C_16O' treatments for taxon 4479946
    T4479946T1v2.out <- boot.diff.wad(T4479946T1, T4479946T2, vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000, tailed.test=1)
    T4479946T1v2.out
  #Create a subset of the data containing only data for taxon 4479946 in all tubes of the 'reference' treatments (i.e., '1_C_16O' & '1_P_12Cplus16O')
    T4479946ref <- data.melted[data.melted$taxon==4479946 & (data.melted$trt.code=="1_C_16O" | data.melted$trt.code=="1_P_12Cplus16O"),]
  #Calculate the molecular weight, GC content, and average number of carbon and oxygen atoms per DNA nucleotide for taxon 4479946:
    T4479946ref.MW.out <- MW.calc(X=T4479946ref, vars=c("density.g.ml", "copies", "tube"))
    T4479946ref.MW.out
  #Calculate the excess atom fraction of 18O (with bootstrapped estimates of uncertainty) in the '1_C_18O' vs. the '1_C_16O' treatment for taxon 4479946
    T4479946T1v2.ape.out <- boot.diff.ape(X.light=T4479946T1, X.heavy=T4479946T2, X.reference=T4479946ref, iso.compare="18O", vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000)
    T4479946T1v2.ape.out
  #Calculate the intrinsic rate of increase (r, with bootstrapped estimates of uncertainty) for taxon 4479946 as determined by 18O incorporation
    T4479946T1v2.r.out <- boot.diff.r(X.light=T4479946T1, X.heavy=T4479946T2, X.reference=T4479946ref, M.soil=Sdat, iso.compare="18O", days=7, vars=c("density.g.ml", "copies", "tube", "trt.code", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, CI=0.90, draws=1000)
    T4479946T1v2.r.out
  #Calculate the bootstrapped (and observed) weighted average density estimates for taxon 4479946 in treatment '1_C_16O' along with the corresponding values for soil mass and total 16S copies from the tubes chosen for each bootstrap sample
    T4479946T1.tube.out <- boot.TUBE.func(X=T4479946T1, M.soil=Sdat, vars=c("density.g.ml", "copies", "tube", "g.soil"), v.frac=50, CI=0.90, draws=1000)
    T4479946T1.tube.out
  #Calculate the flux of carbon into biomass (with bootstrapped estimates of uncertainty) for taxon 4479946 as determined by 18O incorporation
    T4479946T1v2.f.out <- boot.diff.f(X.light=T4479946T1, X.heavy=T4479946T2, X.reference=T4479946ref, M.soil=Sdat, iso.compare="18O", days=7, vars=c("density.g.ml", "copies", "tube", "trt.code", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000)
    T4479946T1v2.f.out
  #Note that the 'message' in the output of most of the functions warns if a taxon was not detected in a tube(s) (as was the case for taxon 244331):
    T244331T1 <- data.melted[data.melted$taxon==244331 & data.melted$trt.code=="1_C_16O",]
    T244331T1.boot.out <- boot.WAD.func(X=T244331T1, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    T244331T1.boot.out
    T244331T2 <- data.melted[data.melted$taxon==244331 & data.melted$trt.code=="1_C_18O",]
    T244331T1v2.out <- boot.diff.wad(T244331T1, T244331T2, vars=c("density.g.ml", "copies", "tube", "trt.code"), CI=0.90, draws=1000, tailed.test=1)
    T244331T1v2.out



  #For treatment "1_C_16O", look at the sum of copies per ul by taxon over all fractions and tubes (gives an idea of realtive abundance of each OTU in this treatment):
  # data.melted$copies[data.melted$trt.code == "1_C_16O"]
  # data.melted$taxon[data.melted$trt.code == "1_C_16O"]
  TEST <- data.frame(taxon=names(tapply(data.melted$copies[data.melted$trt.code == "1_C_16O"], data.melted$taxon[data.melted$trt.code == "1_C_16O"], sum)), tot.copies.ul=as.numeric(tapply(data.melted$copies[data.melted$trt.code == "1_C_16O"], data.melted$taxon[data.melted$trt.code == "1_C_16O"], sum)))
  TEST <- TEST[order(TEST$tot.copies.ul, decreasing=TRUE),]
  plot(x=1:dim(TEST)[1], y=TEST$tot.copies.ul, type="p")
  abline(h=0, col="red")

  1. do the 0.005% level
  2. kick out all OTUs that don;t show up in all tubes (acrosss all treatments within each week)?
  3. see what percent of toatl counts removed by doing htis.

          levels(factor(data.melted$trt.code[data.melted$taxon == "4479946" & data.melted$copies > 0]))

          sort(as.numeric(levels(data.melted$tube)))
          length(levels(data.melted$tube))
          levels(factor(data.melted$tube[data.melted$taxon == "4479946" & data.melted$copies > 0]))
          length(levels(factor(data.melted$tube[data.melted$taxon == "4479946" & data.melted$copies > 0])))

          TEST2 <- data.frame(taxon=character(length(levels(data.melted$taxon))), at.least.35.tubes=logical(length(levels(data.melted$taxon))))
          for (i in 1:length(levels(data.melted$taxon))){
            TEST2$taxon[i] <- levels(data.melted$taxon)[i]
            TEST2$at.least.35.tubes[i] <- length(levels(factor(data.melted$tube[data.melted$taxon == levels(data.melted$taxon)[i] & data.melted$copies > 0]))) >= 35
            # unique(data.melted$taxon[length(levels(factor(data.melted$tube[data.melted$taxon == levels(data.melted$taxon)[i] & data.melted$copies > 0]))) >= 35])
          }
          head(TEST2)



#Filter the data so that only OTUs with an appropriate level of occurrence and replication among the tubes and treatments of the experiment are retained for further analysis:
  #First back up the complete data frame:
    data.melted.all <- data.melted

  #Examining the 0.005% filtering criterion:
    #Calculate the number of OTUs that meet the threshold of making up at least 0.005% of total sequence reads (after the singletons and doubletons were removed):
      OTU.tot.reads <- apply(data[,7:(dim(data)[2]-1)], 2, sum)
      sum(as.numeric(OTU.tot.reads)) == sum(data[,7:(dim(data)[2]-1)])
      tot.reads <- sum(as.numeric(OTU.tot.reads))
      OTU.prop.tot.reads <- OTU.tot.reads / tot.reads
      # OTU.tot.reads[OTU.prop.tot.reads < 0.00005]
      length(OTU.tot.reads[OTU.prop.tot.reads < 0.00005])
      length(OTU.tot.reads[OTU.prop.tot.reads >= 0.00005])    
    
    #For comparison, the total number of OTUs (after the singletons and doubletons were removed) was:
      length(levels(data.melted.all$taxon))
    
    #Calculate the number (and proportion) of sequence reads excluded (after the exclusion of singletons & doubletons) when 
      #the threshold for inclusion of an OTU is set at at least 0.005% of total reads across all reps and treatments: 
      sum(OTU.tot.reads[OTU.prop.tot.reads < 0.00005])
      sum(OTU.tot.reads[OTU.prop.tot.reads < 0.00005]) / tot.reads
      #it is only ~6% of reads excluded using the 0.00005 threshold level
  
  
  #An alternative, and perhaps preferred filtering method is to keep only those OTUs that occurred in all (or nearly all) tubes of the experiment:
    #Subset the melted data to grab only those taxon-fractions with copies present:
      data.melted.occurrences <- data.melted[data.melted$copies > 0,]
        #Convert the factor columns to factor:
          data.melted.occurrences$taxon <- factor(data.melted.occurrences$taxon)
          data.melted.occurrences$SampleID <- factor(data.melted.occurrences$SampleID)
          data.melted.occurrences$trt.code <- factor(data.melted.occurrences$trt.code)
          data.melted.occurrences$tube <- factor(data.melted.occurrences$tube)
          data.melted.occurrences$kingdom <- factor(data.melted.occurrences$kingdom)
          data.melted.occurrences$phylum <- factor(data.melted.occurrences$phylum)
          data.melted.occurrences$class <- factor(data.melted.occurrences$class)
          data.melted.occurrences$order <- factor(data.melted.occurrences$order)
          data.melted.occurrences$family <- factor(data.melted.occurrences$family)
          data.melted.occurrences$genus <- factor(data.melted.occurrences$genus)
          data.melted.occurrences$species <- factor(data.melted.occurrences$species)
      dim(data.melted)
      dim(data.melted.occurrences)
  
    #Create a function to pass to tapply for calculating the number of unique tubes having copies for each taxon (OTU):
      length.unique <- function(X){
        length(unique(X))
      }
  
    #Calculate the number of unique tubes with copies present for each taxon (OTU):
      tubes.per.OTU <- tapply(data.melted.occurrences$tube, data.melted.occurrences$taxon, length.unique)
      tubes.per.OTU <- sort(tubes.per.OTU)
  
    #Keep only those OTUs that occur in at least 34 of the 36 tubes of the experiment:
      dev.off()
      dev.new(width=3.5, height=7)
      par(mfrow=c(2,1))
      hist(tubes.per.OTU, main="")
      abline(v=33.5, col="red")
      plot(x=1:length(tubes.per.OTU), y=as.numeric(tubes.per.OTU), type="l")
      abline(h=33.5, col="red")
      par(mfrow=c(1,1))
      # tubes.per.OTU[as.numeric(tubes.per.OTU) >= 34]
      length(tubes.per.OTU[as.numeric(tubes.per.OTU) >= 34])
  
      dev.off()
  
    #Subset the data.melted dataframe so that it only contains taxon-fractions for OTUs occurring in at least 34 of the 36 tubes:
      data.melted <- data.melted[data.melted$taxon %in% names(tubes.per.OTU[as.numeric(tubes.per.OTU) >= 34]),]
        #Re-convert the factor columns to factor:
          data.melted$taxon <- factor(data.melted$taxon)
          data.melted$SampleID <- factor(data.melted$SampleID)
          data.melted$trt.code <- factor(data.melted$trt.code)
          data.melted$tube <- factor(data.melted$tube)
          data.melted$kingdom <- factor(data.melted$kingdom)
          data.melted$phylum <- factor(data.melted$phylum)
          data.melted$class <- factor(data.melted$class)
          data.melted$order <- factor(data.melted$order)
          data.melted$family <- factor(data.melted$family)
          data.melted$genus <- factor(data.melted$genus)
          data.melted$species <- factor(data.melted$species)
      dim(data.melted.all)
      dim(data.melted)
      
    #Calculate the number (and proportion) of sequence reads excluded (after the exclusion of singletons & doubletons) when 
      #the threshold for inclusion of an OTU is set such that it must occur in at least 34 of the 36 tubes of the experiment: 
      data.reads.filtered <- data[, names(data)[names(data) %in% levels(data.melted$taxon)]]
      sum(data.reads.filtered)
      tot.reads
      #Excluded reads:
        tot.reads - sum(data.reads.filtered)
        (tot.reads - sum(data.reads.filtered)) / tot.reads
        #it is only ~6% of reads excluded using this filtering approach
      #Included reads:
        sum(data.reads.filtered)
        sum(data.reads.filtered) / tot.reads
        #~93% of reads are kept using this filtering approach
  
  
  
  

#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: the reference treatments for the comparisons are restricted to those in the same week of the experiment
  #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       set prop.O.from.water=0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "trt.code", "g.soil"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
  bootstrapped.filenames <- paste("qSIP_output/", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt", "bootstrapped_r.txt", "bootstrapped_C_fluxes.txt"), sep="")
  new.bootstrapped.filenames <- paste("qSIP_output/", "BH_", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt", "bootstrapped_r.txt", "bootstrapped_C_fluxes.txt"), sep="")
  file.rename(from=bootstrapped.filenames, to=new.bootstrapped.filenames)
  summary(all.comparisons)
  dim(all.comparisons)


#Write the results (all.comparisons) to a text file:
  dir.create(path=paste(getwd(), "/qSIP_output", sep=""), showWarnings=FALSE)
  write.table(all.comparisons, "qSIP_output/BH_all_comparisons.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Write the taxa.id dataframe to a text file:
  write.table(taxa.id, "qSIP_output/BH_taxa_ID.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
