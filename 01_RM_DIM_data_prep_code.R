# This code imports the Dimensions week 1 qSIP data sets and prepares the data for qSIP calculations,
# including calculating tube-level WADs for all OTUs and analyzing the shifts among tubes
# There are 20 comparisons, so we will subset the comparisons per ecosystem (5 comparisons each)
# This code only performs grassland (GL) calculations
# This code is modified by Becky Mau from Michi's Freshwater qSIP data...(and further modified by Ben)


#Set working directory and load libraries & scripts:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  library(reshape2)
  source("qSIP_repo/sample.vec.R")            #sample.vec
  source("qSIP_repo/WAD.func.R")              #WAD.func
  source("qSIP_repo/fit.norm.func.R")         #fit.norm.func
  source("qSIP_repo/boot.WAD.func.R")         #boot.WAD.func
  source("qSIP_repo/diff.wad.calc.R")         #diff.wad.calc
  source("qSIP_repo/boot.diff.wad.R")         #boot.diff.wad
  source("qSIP_repo/MW.calc.R")               #MW.calc
  source("qSIP_repo/MW.calc.Schildkraut.R")   #MW.calc.Schildkraut
  source("qSIP_repo/comparison.message.R")    #comparison.message
  source("qSIP_repo/ape.calc.R")              #ape.calc
  source("qSIP_repo/boot.diff.ape.R")         #boot.diff.ape
  source("qSIP_repo/r.calc.R")                #r.calc
  source("qSIP_repo/boot.diff.r.R")           #boot.diff.r
  source("qSIP_repo/boot.TUBE.func.R")        #boot.TUBE.func
  source("qSIP_repo/f.calc.R")                #f.calc
  source("qSIP_repo/boot.diff.f.R")           #boot.diff.f
  source("qSIP_repo/all.taxa.calcs.R")        #all.taxa.calcs
  source("qSIP_repo/WAD.by.taxon.func.R")     #WAD.by.taxon.func
  source("qSIP_repo/WAD.by.taxon.plot.R")     #WAD.by.taxon.plot


#Import raw data & taxomic information and format raw data for analysis:
  #Read in taxonomic information
  # modification: to make melting faster, reading in taxonomy in 1 column with '_' separating phylum, kingdom...
    taxa.id <- read.table("qSIP_data/RM_DIM_L7_taxa_ids.txt", header=T, sep="\t", stringsAsFactors=T, na.strings="")
    head(taxa.id)
    names(taxa.id)
  #The number serves as a unique identifier code for each taxon to the "taxa.id" data frame:
    
  #NOTE: treatment code names cannot contain spaces
    data <- read.table("qSIP_data/RM_DIM_final_qSIP_data_file.txt", header=T, sep="\t", stringsAsFactors=T, check.names=F)
    dim(data)
    names(data)
    head(data)
    
  #Add a column for the sum of proportional abundance of all taxa by fraction
    data$sum.abundance <- rowSums(data[,7:ncol(data)])
    data$sum.abundance

  #Calculate number of copies per uL, based on relative abundance and total number of copies per uL:
    ncopies <- data$neat.avg.16S.copies*data[,7:(ncol(data)-1)]
    dim(ncopies)
    ncopies <- cbind(data[,1:6], ncopies)  # add first 6 columns of data to ncopies
    dim(ncopies)
    head(ncopies)
    
  #Melt data into long format by tube, sample, tmt, rep, fraction, DNA conc, and density;
  #Do this for copies.ul and for relative abundance, which is just our data file. Merge these to into 1 masterfile: data.melted
    ncopies.melted <- melt(ncopies, id=c("Sample", "fraction", "iso.treat.eco", "neat.avg.16S.copies", "Density.g.ml", "DNA.ng.ul"), measure.vars=as.character(1:length(taxa.id$taxon)), variable.name="taxon", value.name="copies.ul")
    rel.abundance.melted <- melt(data, id=c("Sample", "fraction", "iso.treat.eco", "neat.avg.16S.copies", "Density.g.ml", "DNA.ng.ul"), measure.vars=as.character(1:length(taxa.id$taxon)), variable.name="taxon", value.name="rel.abundance")
    data.melted <- merge(ncopies.melted, rel.abundance.melted)
    head(data.melted)

  #Merge taxa data and reorder data frame by taxon and SampleID AND FRACTION
    data.melted <- merge(data.melted, taxa.id)
    data.melted <- data.melted[order(data.melted$taxon, data.melted$Sample, data.melted$fraction),]
    row.names(data.melted) <- 1:dim(data.melted)[1]     ####BJK - RENAME OBSERVATIONS TO BE SEQUENTIAL
    head(data.melted)


  #Import data frame containing the treatment comparisons to perform:
  #NOTE: THE DURATION OF THE INCUBATION 'days' IS MADE-UP TO ENABLE RUNNING 'all.taxa.calcs' BELOW:
    Tcompare.GL <- read.table("qSIP_data/RM_DIM_TreatmentComparisons_GL.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","character","character","character","numeric","character"))
    summary(Tcompare.GL)
    Tcompare.GL


  #Read in the list of all the sample-fractions prepped for sequencing:
    seqd.data <- read.table("qSIP_data/RM_DIM_Sequenced_Fractions.txt", header=T, sep="\t", stringsAsFactors=F, check.names=F)


#Calculate the number of missing fractions per replicate based on sequencing failures:
  #Create a vector of sample-fractions that were submitted for sequencing:
    seqd <- seqd.data$sample_fraction

  #Create a vector of sample-fractions that passed sequencing (i.e., those that ended up in the qSIP data set):
    passed <- paste(data$Sample, data$fraction, sep="_")

  #Create a vector of sample-fractions that failed sequencing:
    failed <- setdiff(seqd, passed)

  #Numbers of sample-fractions that were sequenced, passed, and failed:
    length(seqd)
    length(passed)
    length(failed)

  #Create vectors of tubes (replicates) that were sequenced, passed, and failed:
    seqd.tube <- gsub(pattern="(.*)\\_(.*)", replacement="\\1", x=seqd, perl=TRUE)
    passed.tube <- gsub(pattern="(.*)\\_(.*)", replacement="\\1", x=passed, perl=TRUE)
    failed.tube <- gsub(pattern="(.*)\\_(.*)", replacement="\\1", x=failed, perl=TRUE)

  #Put all of this information together into a data.frame that lists the number of missing fractions per replicate based on sequencing failures:
    fracs.per.rep <- data.frame(matrix(NA, nrow=length(levels(data$Sample)), ncol=5))
    names(fracs.per.rep) <- c("tube", "iso.treat.eco", "num.seqd.fracs", "num.passed.fracs", "num.missing.fracs")
    for(i in 1: length(levels(data$Sample))){
      fracs.per.rep$tube[i] <- levels(data$Sample)[i]
      fracs.per.rep$iso.treat.eco[i] <- unique(as.character(data$iso.treat.eco[data$Sample == levels(data$Sample)[i]]))
      fracs.per.rep$num.seqd.fracs[i] <- sum(seqd.tube == levels(data$Sample)[i])
      fracs.per.rep$num.passed.fracs[i] <- sum(passed.tube == levels(data$Sample)[i])
      fracs.per.rep$num.missing.fracs[i] <- sum(failed.tube == levels(data$Sample)[i])
    }
    fracs.per.rep$tube <- factor(fracs.per.rep$tube)
    fracs.per.rep$iso.treat.eco <- factor(fracs.per.rep$iso.treat.eco)
    fracs.per.rep


#Write the fracs.per.rep dataframe to a text file:
  write.table(fracs.per.rep, "qSIP_output/RM_DIM_fractions_per_replicate.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Calculate WADs for each tube and taxon (Grassland only):
  data.melted.GL <- data.melted[data.melted$iso.treat.eco %in% c("12C_18O_N.GL", "12C_18O.GL", "12C_N.GL", "12C.GL", "13C_N.GL", "13C.GL", "16O.GL", "18O.GL"),]
  data.melted.GL$taxon <- factor(data.melted.GL$taxon)
  data.melted.GL$Sample <- factor(data.melted.GL$Sample)
  data.melted.GL$iso.treat.eco <- factor(data.melted.GL$iso.treat.eco)
  row.names(data.melted.GL) <- 1:dim(data.melted.GL)[1]
  WAD.by.taxon.GL <- WAD.by.taxon.func(X=data.melted.GL, vars=c("taxon", "Density.g.ml", "copies.ul", "Sample", "iso.treat.eco"))
  #Look at the results:
    names(WAD.by.taxon.GL)          #names of the two data frames in the output list
    head(WAD.by.taxon.GL$obs.wads)  #looking at the head of the first data frame
    head(WAD.by.taxon.GL[[1]])      #another way to look at the head of the first data frame
    WAD.by.taxon.GL$reps.by.trt     #looking at the second data frame
    WAD.by.taxon.GL[[2]]            #another way to look at the second data frame
  
  #Quick and dirty look at the level of replication among treatments and the occurrences of data for taxa in tubes 
    table(data.melted.GL$iso.treat.eco, data.melted.GL$Sample)
    table(data.melted.GL$taxon, data.melted.GL$Sample)


#Plot WADs for each taxon and treatment:
  graphics.off()
  pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_plots.pdf", width=6, height=11)
  WAD.SE.by.taxon.GL <- WAD.by.taxon.plot(LIST=WAD.by.taxon.GL, percentile=0.95)
  dev.off()
  #look at the head of the output data frame:
    head(WAD.SE.by.taxon.GL)


#Spot-checking that SE's match up with observations:
  WAD.by.taxon.GL$reps.by.trt
  head(WAD.by.taxon.GL$obs.wads)
  head(WAD.SE.by.taxon.GL)
  sum(as.numeric(apply(WAD.by.taxon.GL$obs.wads[,16:18], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL[,2], na.rm=TRUE)
  sum(as.numeric(apply(WAD.by.taxon.GL$obs.wads[,c(12,14,15)], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL[,3], na.rm=TRUE)
  sum(as.numeric(apply(WAD.by.taxon.GL$obs.wads[,c(2,13,19)], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL[,8], na.rm=TRUE)


#Select the data for the tube-offset correction analysis:
LIST=WAD.by.taxon.GL
treatments=c("16O.GL", "12C.GL", "12C_N.GL", "18O.GL")

obs.wads.by.taxon <- LIST[[1]]
reps.by.trt <- LIST[[2]]

reps.by.trt <- reps.by.trt[reps.by.trt$iso.treat.eco %in% treatments,]
  reps.by.trt$iso.treat.eco <- factor(reps.by.trt$iso.treat.eco)
  reps.by.trt$R1 <- factor(reps.by.trt$R1)
  reps.by.trt$R2 <- factor(reps.by.trt$R2)
  reps.by.trt$R3 <- factor(reps.by.trt$R3)

curr.data <- cbind(taxon=obs.wads.by.taxon[,1], obs.wads.by.taxon[,names(obs.wads.by.taxon) %in% as.character(unlist(reps.by.trt[,2:4]))])


#Remove any taxon that does not occur in all 12 tubes:
curr.data <- curr.data[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == 0, ]
curr.data$taxon <- factor(curr.data$taxon)


#Unsorted line graph of WADs -- taxon numbers are the same across tubes -- (all replicates: 4 trts * 3 reps/trt = 12 tubes):
#####{
graphics.off()
dev.new(width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="green")           #R1
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="red")             #R2
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="yellow")         #R3
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="green")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="red")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="yellow")
#12C.GL
  # points(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="purple")         #R1
  # points(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="blue")           #R2
  # points(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="orange")         #R3
  lines(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), col="purple")
  lines(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), col="blue")
  lines(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), col="orange")
#12C_N.GL
  # points(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="cyan")            #R1
  # points(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="magenta")         #R2
  # points(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="wheat")           #R3
  lines(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), col="cyan")
  lines(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), col="magenta")
  lines(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), col="wheat")
#18O.GL
  # points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="gray")            #R1
  # points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="brown")           #R2
  # points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="darkgoldenrod2")  #R3
  lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="gray")
  lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="brown")
  lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="darkgoldenrod2")
#####}


#Unsorted line graph of WADs -- taxon numbers are the same across tubes -- (only 16O & 18O replicates: 2 trts * 3 reps/trt = 6 tubes):
#(note: 16O reps are all black in this plot)
#####{
graphics.off()
dev.new(width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")         #R1
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")         #R2
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")        #R3
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="black")
#18O.GL
# points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="gray")            #R1
# points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="brown")           #R2
# points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="darkgoldenrod2")  #R3
lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="gray")
lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="brown")
lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="darkgoldenrod2")
#####}


graphics.off()


#Find the rank-order of taxa in each tube (ranked by WAD) & add this info to the dataframe of WADs by tube (creates a new dataframe with WADs & ranks):
curr.num.reps <- dim(reps.by.trt)[1] * (dim(reps.by.trt)[2]-1)
rep.orders <- data.frame(matrix(NA, nrow=dim(curr.data)[1], ncol=curr.num.reps))
counter <- 1
for (i in 1:length(treatments)){
  for (j in 1:(dim(reps.by.trt)[2]-1)){
    d <- curr.data[, names(curr.data) == as.character(reps.by.trt[reps.by.trt[,1] == treatments[i], 1+j])]
    o <- order(d)
    r <- d[o]
    s <- order(r)
    rep.orders[,counter] <- s[order(o)]
    names(rep.orders)[counter] <- paste(names(reps.by.trt)[1+j], as.character(treatments[i]), "order", sep=".")
    counter <- counter+1
  }
}
curr.data.orders <- data.frame(rep.orders, curr.data)
names(curr.data.orders) <- c(names(rep.orders), names(curr.data))
for (i in 2:dim(curr.data)[2]){
  rep.name <- as.character(names(reps.by.trt[2:dim(reps.by.trt)[2]])[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 2, sum) == 1])
  tmt.name <- as.character(reps.by.trt[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 1, sum) == 1, 1])
  names(curr.data.orders)[curr.num.reps+i] <- paste(rep.name, tmt.name, sep=".")
}
head(curr.data.orders)


#Select the (unlabeled) treatments to include in a global average:
tmts.to.average <- c("16O.GL", "12C.GL", "12C_N.GL")


#Get the rank-order of taxa according to mean WAD across reps & add this to the dataframe:
d <- curr.data[, as.character(names(curr.data)) %in% as.character(unlist(reps.by.trt[reps.by.trt[,1] %in% tmts.to.average, 2:dim(reps.by.trt)[2]]))]
m <- apply(d, 1, mean, na.rm=TRUE)
o <- order(m)
r <- m[o]
s <- order(r)
mean.order <- s[order(o)]
assign(x=paste("mean", "WAD", "order", sep="."), value=mean.order)
curr.data.orders <- data.frame(mean.WAD.order, curr.data.orders)
head(curr.data.orders)


#Verify that there are no longer any missing taxa from tubes in the full dataset:
apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum)   #The number of replicates in curr.data for which a given taxon does not occur
sort(apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum))   #The number of replicates in curr.data for which a given taxon does not occur
curr.data$taxon[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == dim(curr.data)[2]-1]   #Those taxa that do not occur in any of the replicates of curr.data


#Verify that there are no longer any missing taxa from tubes in only the subset of unlabeled treatments:
tmts.to.average.col.names <- c(paste("R1", tmts.to.average, sep="."), paste("R2", tmts.to.average, sep="."), paste("R3", tmts.to.average, sep="."))
WADs.unlabeled.GL <- curr.data.orders[, names(curr.data.orders) %in% tmts.to.average.col.names]
sort(apply(WADs.unlabeled.GL, 1, function(x) sum(is.na(x))))


#Resorted graph of WADs -- taxon numbers are NOT the same across tubes -- (all replicates: 4 trts * 3 reps/trt = 12 tubes):
#####{
graphics.off()
dev.new(width=6, height=7.74)
# pdf(file="qSIP_output/WAD_by_taxon_resorted_tube_plots.pdf", width=6, height=11)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$R2.16O.GL.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$R3.16O.GL.order, pch=21, cex=0.7, col="black", bg="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$R1.12C.GL.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$R2.12C.GL.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$R3.12C.GL.order, pch=21, cex=0.7, col="black", bg="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$R1.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$R2.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$R3.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="wheat")
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$R1.18O.GL.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$R2.18O.GL.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$R3.18O.GL.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
#####}


#Define a new function to fit a normal distribution to a cdf:
##### NOTE: 'cum.y.func' here wrongly uses the cumulative sum of y-values to generate the cdf; it should instead do so using cumulative areas under the curve:
#####{
### Given an x (e.g. dna density) and a y (e.g. abundance), fit a normal distribution
# and return stats.
#
#			output = fit.norm.func(x, y, CI)
#
#			x: data in x (e.g. dna density)
#			y: data in y (e.g. raw concentration, mass or abundance)
#			CI: Confidence interval (0-1)
#			-------------------------------------------------------
#			output: list of: convergence, mean, stdev, NLL, meanCI (lower and upper), stdevCI (lower, upper)

fit.norm.func <-	function(x, z, CI){

#### MODIFIED FROM THE SCRIPT IN qSIP_repo TO RUN DIRECTLY ON z AND NOT ON y USING THE ERRONEOUS cum.y.func ####

# I Calculate (z) -- the cumulative fraction of total from y (y = raw abundance or mass):
    cum.y.func <-  function(y){
          z <- numeric()
        for (r in 1:length(y)){
          z[r] <- sum(y[1:r]) / sum(y)
        }
        z
      }

# II Calculate the normal cdf fit to the data for the parameters specified and uses 
	#this for the mean in a normal distribution to find the NLL for the specified parameters.
	#(i.e., this is a regression problem, using the normal cdf as the regression model)
    NLL.norm.func <-	function(parm, x, z){
		  	  Zhats <- pnorm(x, mean=parm[1], sd=parm[2])
		  	  NLLset <- c()
		  	  for (i in 1:length(z)){
			    NLLset[i] <- -log(dnorm(z[i], mean=Zhats[i], sd=sd(z)))
			  }
			  NLL <- sum(NLLset)
			  NLL
			}

# III Calculate NLLs for the data across a range of parameter values:
    NLLall.norm.func <-	function(m.lo, m.hi, m.inc, sd.lo, sd.hi, sd.inc, x, z){
			  means <- seq(m.lo, m.hi, m.inc)
			  stdevs <- seq(sd.lo, sd.hi, sd.inc)
			  NLLmat <- matrix(nrow=length(means), ncol=length(stdevs))
			  for (r in 1:length(means)){
			    for (d in 1:length(stdevs)){
			      NLLmat[r,d] <- NLL.norm.func(parm=c(means[r], stdevs[d]), x=x, z=z)
			    }
			  }
			  output <- list(means=means, stdevs=stdevs, NLLmat=NLLmat)
			  output
			}
		
# IV Function that writes 'NA' to all values of the list generated by optim when it throws an error:
    error.optim.func <-	function(){
			  counts <- as.integer(c(NA,NA), length=2)
			  convergence <- as.integer(NA)
			  names(counts) <- c("function", "gradient")
			  list(par=c(NA,NA), value=NA, counts=counts, convergence=convergence)
			}

# V Function that catches errors at the optimization step (either data errors or optim errors), and calls the function above rather than halting 
    robust.optim <-	function(par, fn, gr=NULL, ..., method, lower=-Inf, upper=Inf, control, hessian=FALSE){
			  tryCatch(optim(par, fn, gr=gr, ..., method=method, lower=lower, upper=upper, control=control, hessian=hessian), error=function(cond){message(cond); error.optim.func()})
			}
		
# Define a wrapper function to fit normal distribution and return stats:
 #start.values = candidate parameters (mean & stdev) for normal distribution
 #x = data in x (e.g., density)
 #y = raw data in y (e.g., raw concentration, mass, or abundance)...NOT CUMULATIVE (the function automatically calculates that)
 #CI = the confidence interval you want returned (0-1)
  # y <- y[order(x)]  #Sort the data according to ascending x
	x <- x[order(x)]	#Sort the data according to ascending x
  # z <- cum.y.func(y)
		
	start.values <- c(mean(x), 0.1*mean(x))
	outNM <- robust.optim(par=start.values, fn=NLL.norm.func, x=x, z=z, method="Nelder-Mead", control=list(trace=1, maxit=10000))
			if (!is.na(outNM$convergence) & outNM$convergence == 0){
			  NLL.crit <- outNM$value+(0.5*(qchisq(p=(CI), df=2)))
			  NLLall.means <- NLLall.norm.func(m.lo=outNM$par[1]*(1-0.05), m.hi=outNM$par[1]*(1+0.05), m.inc=(0.1*outNM$par[1])/2500, sd.lo=outNM$par[2], sd.hi=outNM$par[2], sd.inc=0, x=x, z=z)
			  NLLall.stdevs <- NLLall.norm.func(m.lo=outNM$par[1], m.hi=outNM$par[1], m.inc=0, sd.lo=0, sd.hi=10*outNM$par[2], sd.inc=(10*outNM$par[2])/1000, x=x, z=z)
			  mean.LCI <- min(NLLall.means$means[NLLall.means$NLLmat <= NLL.crit], na.rm=TRUE)
			  mean.UCI <- max(NLLall.means$means[NLLall.means$NLLmat <= NLL.crit], na.rm=TRUE)
			  stdev.LCI <- min(NLLall.stdevs$stdevs[NLLall.stdevs$NLLmat <= NLL.crit], na.rm=TRUE)
			  stdev.UCI <- max(NLLall.stdevs$stdevs[NLLall.stdevs$NLLmat <= NLL.crit], na.rm=TRUE)
			  output <- list(convergence=outNM$convergence, mean=outNM$par[1], stdev=outNM$par[2], NLL=outNM$value, meanCI=c(mean.LCI, mean.UCI), stdevCI=c(stdev.LCI, stdev.UCI))
			  }
			  else{
			    output <- list(convergence=NA, mean=NA, stdev=NA, NLL=NA, meanCI=c(NA, NA), stdevCI=c(NA, NA))
			  }
	return(output)
}
#####}


#Fit a normal cdf to all unlabeled WADs arranged according to mean WAD across reps:
#There are two possible ways of doing this; the second one yields crazy-high variance:
  # (1) Normal cdf fit to the mean of all unlabeled data (takes a few minutes to compute):
  new.order <- order(curr.data.orders$mean.WAD.order)
  WADs.unlabeled.GL.norm.fit <- fit.norm.func(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], z=curr.data.orders$mean.WAD.order[new.order]/max(curr.data.orders$mean.WAD.order), CI=0.90)
  WADs.unlabeled.GL.norm.fit
  # (2) Normal cdf fit to all unlabeled data points (takes a few minutes to compute):
  WADs.unlabeled.GL.norm.fit.all <- fit.norm.func(x=as.numeric(unlist(WADs.unlabeled.GL)), z=rep(curr.data.orders$mean.WAD.order[new.order], 9)/max(curr.data.orders$mean.WAD.order), CI=0.90)
  WADs.unlabeled.GL.norm.fit.all


#Sorted graph of WADs -- taxon numbers are the same across tubes -- (only 16O replicates: 3 trts * 3 reps/trt = 9 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_unlabeled_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="wheat")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)
  

#Sorted graph of WADs -- taxon numbers are the same across tubes -- (only 18O replicates: 1 trt * 3 reps/trt = 3 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_labeled_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Sorted graph of WADs -- taxon numbers are the same across tubes -- (16O & 18O replicates: 4 trts * 3 reps/trt = 12 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_all_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="wheat")
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)
  

graphics.off()


#Fit a normal cdf to the data (arranged according to mean WAD across reps) within each tube (12 tubes) plus the global unlabeled mean:
WAD.GL.norm.fit.parms <- data.frame(matrix(NA, nrow=dim(curr.data)[2], ncol=7))
names(WAD.GL.norm.fit.parms) <- c("trt", "tube", "rep", "tcode", "mean", "stdev", "NLL")
  #Global mean of all unlabeled tubes (normal cdf fit to the taxon-means of all unlabeled data):
  WAD.GL.norm.fit.parms$trt[1] <- "unlabeled"
  WAD.GL.norm.fit.parms$tube[1] <- "global"
  WAD.GL.norm.fit.parms$rep[1] <- "G"
  WAD.GL.norm.fit.parms$tcode[1] <- "G.unlab"
  WAD.GL.norm.fit.parms$mean[1] <- WADs.unlabeled.GL.norm.fit$mean
  WAD.GL.norm.fit.parms$stdev[1] <- WADs.unlabeled.GL.norm.fit$stdev
  WAD.GL.norm.fit.parms$NLL[1] <- WADs.unlabeled.GL.norm.fit$NLL
  #Calculate parameters for each tube:
  new.order <- order(curr.data.orders$mean.WAD.order)
  for (i in 2:dim(curr.data)[2]){
    trt.name <- as.character(reps.by.trt[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 1, sum) == 1, 1])
    rep.name <- as.character(names(reps.by.trt[2:dim(reps.by.trt)[2]])[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 2, sum) == 1])
    WADs.GL.norm.fit.temp <- fit.norm.func(x=eval(parse(text=paste("curr.data.orders$", rep.name, ".", trt.name, sep="")))[new.order], z=curr.data.orders$mean.WAD.order[new.order]/max(curr.data.orders$mean.WAD.order), CI=0.90)
    WAD.GL.norm.fit.parms$trt[i] <- trt.name
    WAD.GL.norm.fit.parms$tube[i] <- reps.by.trt[as.character(reps.by.trt[,1]) == trt.name, names(reps.by.trt) == rep.name]
    WAD.GL.norm.fit.parms$rep[i] <- rep.name
    WAD.GL.norm.fit.parms$tcode[i] <- paste(rep.name, trt.name, sep=".")
    WAD.GL.norm.fit.parms$mean[i] <- WADs.GL.norm.fit.temp$mean
    WAD.GL.norm.fit.parms$stdev[i] <- WADs.GL.norm.fit.temp$stdev
    WAD.GL.norm.fit.parms$NLL[i] <- WADs.GL.norm.fit.temp$NLL
    rm(rep.name, trt.name, WADs.GL.norm.fit.temp)
  }
WAD.GL.norm.fit.parms


#For each unlabeled tube, calculate the shift from the global unlabeled mean and apply that shift to get the "corrected mean":
WAD.GL.norm.fit.parms$shift.mean[WAD.GL.norm.fit.parms$trt != "18O.GL"] <- WAD.GL.norm.fit.parms$mean[WAD.GL.norm.fit.parms$tcode == "G.unlab"] - WAD.GL.norm.fit.parms$mean[WAD.GL.norm.fit.parms$trt != "18O.GL"]
WAD.GL.norm.fit.parms$corr.mean[WAD.GL.norm.fit.parms$trt != "18O.GL"] <- WAD.GL.norm.fit.parms$shift.mean[WAD.GL.norm.fit.parms$trt != "18O.GL"] + WAD.GL.norm.fit.parms$mean[WAD.GL.norm.fit.parms$trt != "18O.GL"]
WAD.GL.norm.fit.parms


#Apply the shift to 'correct' the unlabeled data:
WAD.GL.norm.fit.parms.unlab <- WAD.GL.norm.fit.parms[WAD.GL.norm.fit.parms$shift.mean != 0 & !is.na(WAD.GL.norm.fit.parms$shift.mean),]
row.names(WAD.GL.norm.fit.parms.unlab) <- 1:dim(WAD.GL.norm.fit.parms.unlab)[1]
unlab.corr <- data.frame(matrix(NA, nrow=dim(curr.data.orders)[1], ncol=dim(WAD.GL.norm.fit.parms.unlab)[1]))
for (i in 1:dim(WAD.GL.norm.fit.parms.unlab)[1]){
  names(unlab.corr)[i] <- paste(WAD.GL.norm.fit.parms.unlab$tcode[i], "corr", sep=".")
  unlab.corr[,i] <- curr.data.orders[, names(curr.data.orders) == WAD.GL.norm.fit.parms.unlab$tcode[i]] + WAD.GL.norm.fit.parms.unlab$shift.mean[i]
}
curr.data.corr <- data.frame(curr.data.orders, unlab.corr)
rm(unlab.corr)
curr.data.corr


#Sorted graph of "corrected" unlabeled WADs -- taxon numbers are the same across tubes -- (only 16O replicates: 3 trts * 3 reps/trt = 9 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_corrected_unlabeled_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data.corr[,c(19:21,27:35)], na.rm=TRUE)
  x.max <- max(curr.data.corr[,c(19:21,27:35)], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Corrected WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.corr$R2.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.corr$R3.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.corr$R2.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.corr$R1.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.corr$R2.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.corr$R3.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.corr$R2.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.corr$R3.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.corr$R1.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.corr$R2.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.corr$R3.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.corr$R2.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.corr$R3.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="wheat")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.corr$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.corr$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.corr$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Sorted graph of "corrected" unlabeled WADs -- taxon numbers are the same across tubes -- (corrected 16O replicates with uncorrected 18O replicates shown: 4 trts * 3 reps/trt = 12 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_corrected_unlabeled_&_labeled_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data.corr[,c(19:21,27:35)], na.rm=TRUE)
  x.max <- max(curr.data.corr[,c(19:21,27:35)], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Corrected WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.corr$R2.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.corr$R3.16O.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.corr$R2.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.corr$R1.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.corr$R2.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.corr$R3.12C.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.corr$R2.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.corr$R3.12C.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.corr$R1.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.corr$R2.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.corr$R3.12C_N.GL.corr, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.corr$R2.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.corr$R3.12C_N.GL.corr[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="wheat")
#18.O.GL
  points(x=curr.data.corr$R1.18O.GL, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.corr$R2.18O.GL, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.corr$R3.18O.GL, y=curr.data.corr$mean.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.corr$mean.WAD.order)
  # lines(x=curr.data.corr$R1.18O.GL[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.corr$R2.18O.GL[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.corr$R3.18O.GL[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.corr$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.corr$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.corr$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#For the labeled tubes, calculate the taxon-secific shift in WAD versus the unlabeled global mean for each taxon:
unlab.corr.names <- c("R1.16O.GL.corr", "R1.12C_N.GL.corr", "R2.12C_N.GL.corr", "R3.12C_N.GL.corr", "R2.16O.GL.corr", "R3.16O.GL.corr", "R1.12C.GL.corr", "R2.12C.GL.corr", "R3.12C.GL.corr")
lab.names <- c("R1.18O.GL", "R2.18O.GL", "R3.18O.GL")
curr.data.lab <- curr.data.corr[, lab.names]
curr.data.lab.shift <- curr.data.lab
curr.data.lab.shift[!is.na(curr.data.lab.shift)] <- NA
names(curr.data.lab.shift) <- paste(lab.names, "shift", sep=".")
for (i in 1:dim(curr.data.lab)[2]){
  curr.data.lab.shift[,i] <- apply(curr.data.corr[, unlab.corr.names], 1, mean) - curr.data.lab[i]
}
curr.data.lab.shift


#Plot histograms of shift in WAD for each labeled tube:
graphics.off()
dev.new(width=6, height=7.74)
par(mfrow=c(3,1))
for (i in 1:dim(curr.data.lab.shift)[2]){
  hist(curr.data.lab.shift[,i], breaks=seq(-0.05, 0.05, 0.0025), xlim=c(min(curr.data.lab.shift), max(curr.data.lab.shift)), main=names(curr.data.lab)[i])
}
par(mfrow=c(1,1))


graphics.off()




# NEXT:
# 1) remove some of the taxa in the 'positive tail' of the distribution of WAD-shifts in a labeled tube (i.e., remove putative growing taxa)
# 2) fit a normal distribution to the remaining taxa
# 3a) from this fitted distribution, calculate the mean (and offset relative to the global unlabeled mean), stdev, NLL (or some other measure of goodness of fit that accounts for smaller sample size)
# 3b) as more and more taxa are removed, the mean WAD may start to shift to the left (i.e., get smaller); in this case we may want to try and use only the 'negative' or 'left' half of the distribution to calculate the stdev and NLL/goodnes of fit
# 4) compare these metrics to those of the corrected, unlabeled tubes (see the dataframes above: 'WAD.GL.norm.fit.parms' OR 'WAD.GL.norm.fit.parms.unlab')
# 5) repeat 1-4 until the best fit is found
# 6) apply the best-fit offset from #5 to ALL the data in the labeled tube
# 7) Bonus: also try plotting the shift in WAD vs. taxon-specific stddev in WAD for each taxon




#NEW IDEAS WITH BRUCE  2/14/2017:

# plot labeled tube vs unlabeled mean values (or a resampling of unlabeled values)
# find max absolute residual
# delete that value
# go through and pull another (1, then 2, then 3, ....)
# tablate average offset and r2 value
# when do you stop? - go through all data until had to keep 10



#for now one labeled tube at a time (largest average residual across all tubes -shoot for that)
# DONE Do what BH did (apply 50% high taxa), but pull out same taxon from unlabeled and labeled

# ALREADY RECORDED BELOW: BH did largest abs value of residual, could abs value of resid /  Sd of that taxon to id ones to pull out ; could also do random ; could also focus on positive residuals only
# DONE how to compare distributions: calculate offset (via slope=1 regression), apply offset, calculate SD of entire remaining distrobition, mean of the distribtion, corr (as BH did), sample size

# DONE apply 50% high taxa, then start with lowest positive residual (or lowest delta WAD the absulte lowest), start with 10 taxa and build up adding next lowest until magic happens
# then do set intersection of bottom up and top-down


# DONE TABLE:
# DONE Taxon, cntrl WAD, labeled WAD, N, corr, offset, global mean , SD



# DONE -SD threshold of labeled
#
# DONE -Plot variance or residuals with each iteration
#
# DONE -Check constant ylim and xlim in iterative plots
#
# -Plot ave labeled vs ave unlabeled?
#
# -exclude HIPs in unlabeled tube vs unlabeled mean plot and/or in labeled tube vs unlabeled mean plot?
#
# -largest abs value of residual
#
# -abs value of resid /  Sd of that taxon to id ones to pull out
#
# -could also do random
#
# DONE -label each plot with next taxon excluded
#
# DONE -fitted norm mean & SD
#
# -get subsets of taxa kept & tossed & maybes at the sweet spots (venn diagrams)
#
# DONE -do shift-corrections of unlabeled tubes (above) in same way as labeled tubes (below)?  (using fitted-normal mean)
#
# -using the mean of unlabeled WADs is okay (don't need to do single tubes) ... I think (BH thinks this is okay, anyway)
#
# -using a single labeled tube at a time is the way to go (do each indepepndently, find the intersection, then redo for each tub on that final set)
#
# -additional metrics to assess fit of algorithm? -- kurtosis, skewness of normal-fit? ; -- diff/compare empirical mean to normal-fitted mean? (also sd)?
#
# -which algorithm(s)?  - do a few to make sure they converge (not a huge priority, though)
#
# -automate the selection of non-growing taxa: choose lowest 5% of SD diff and slope/intercept; then choose maximum overlapping set (intersection); do this for tube 1, 2, 3, then calculate intersection
#
# -ultimately, function will: feed in set of labeled and unlabeled tubes; it will calculate and apply the correction and spit out corrected density


# (write a function to add in ad-hoc iterations) -- 2 hrs
# (function: to correct the control tubes - cleanup exisitng code) -- 1.5 hrs
# function: correct the data according to the specified factor -- 2 hrs






#Function to create the 'curr.data.corr' data frame:


#Functions to create the 'putative.nongrower.metrics', 'taxa.in', and 'taxa.out' data.frames:

source("qSIP_repo/find.labeled.correction.R")            #find.labeled.correction
source("qSIP_repo/td.pos.resid.R")                       #td.pos.resid
source("qSIP_repo/td.abs.resid.R")                       #td.abs.resid
source("qSIP_repo/bu.abs.resid.R")                       #bu.abs.resid



###### Compare replicate #1 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:


#Iterate through the remaining taxa to create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa.
#And simultaneously create three more data frames: one that lists the taxa included and one the taxa excluded for each iteration, the function also returns the raw data filtered according to the specifiec SD thresholds.
#Note: the 'fit.norm.func' function calls in these functions slow them process down substantially (i.e., for ~60 taxa: from <1min without them to ~10min with them)
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest positive residual:
    system.time(R1.18O.GL.td.pos.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.pos.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest absolute value residual:
    system.time(R1.18O.GL.td.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with only the set of taxa having the lowest delta-WAD after imposing SD thresholds; iteratively add taxa with the next-smallest absolute value residual (this is effectively the same as 'td.pos.resid'):
    system.time(R1.18O.GL.bu.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="bu.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))

#Write the find.labeled.correction output tables to text files:
  #td.pos.resid results:
    write.table(R1.18O.GL.td.pos.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.pos.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.pos.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.pos.resid.list$data.low.SD, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #td.abs.resid results:
    write.table(R1.18O.GL.td.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #bu.abs.resid results:
    write.table(R1.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.bu.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.bu.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.bu.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)



#Function to create plots for assessing the fit of each iterated subset of taxa for identifying non-growers:

source("qSIP_repo/find.labeled.correction.plot.R")       #find.labeled.correction.plot

graphics.off()
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R1_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/")
system('open qSIP_output/Figures/RM_DIM_GL_R1_18O_GL_td_pos_resid_plots.pdf')



#Function to quantitatively assess the fit of each iterated subset of taxa and identify candidate sets of non-growers along with one final set of non-growers:

source("qSIP_repo/select.best.iteration.R")              #select.best.iteration


#Finding and plotting the best set of iterations:
R1.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R1.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.20)
R1.18O.GL.td.pos.resid.best.iteration.list

graphics.off()
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R1_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=R1.18O.GL.td.pos.resid.best.iteration.list$freq.iterations, highlight.col=c("gold", "red", "magenta"))
system('open qSIP_output/Figures/RM_DIM_GL_R1_18O_GL_td_pos_resid_plots.pdf')


#Finding and plotting the single best iteration:
R1.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R1.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
R1.18O.GL.td.pos.resid.best.iteration.list

graphics.off()
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R1_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=R1.18O.GL.td.pos.resid.best.iteration.list$best.iteration, highlight.col="magenta")
system('open qSIP_output/Figures/RM_DIM_GL_R1_18O_GL_td_pos_resid_plots.pdf')








graphics.off()


#Real runs:
R1.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R1.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
R1.18O.GL.td.pos.resid.best.iteration.list
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R1_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=R1.18O.GL.td.pos.resid.best.iteration.list$best.iteration, highlight.col="magenta")

R1.18O.GL.td.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R1.18O.GL.td.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
R1.18O.GL.td.abs.resid.best.iteration.list
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.td.abs.resid.list, filename="RM_DIM_GL_R1_18O_GL_td_abs_resid_plots", path="qSIP_output/Figures/", highlight=R1.18O.GL.td.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")

R1.18O.GL.bu.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R1.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
R1.18O.GL.bu.abs.resid.best.iteration.list
find.labeled.correction.plot(find.labeled.correction.list=R1.18O.GL.bu.abs.resid.list, filename="RM_DIM_GL_R1_18O_GL_bu_abs_resid_plots", path="qSIP_output/Figures/", highlight=R1.18O.GL.bu.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")






###### Compare replicate #2 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:


#Iterate through the remaining taxa to create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa.
#And simultaneously create three more data frames: one that lists the taxa included and one the taxa excluded for each iteration, the function also returns the raw data filtered according to the specifiec SD thresholds.
#Note: the 'fit.norm.func' function calls in these functions slow them process down substantially (i.e., for ~60 taxa: from <1min without them to ~10min with them)
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest positive residual:
    system.time(R2.18O.GL.td.pos.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R2.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.pos.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest absolute value residual:
    system.time(R2.18O.GL.td.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R2.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with only the set of taxa having the lowest delta-WAD after imposing SD thresholds; iteratively add taxa with the next-smallest absolute value residual (this is effectively the same as 'td.pos.resid'):
    system.time(R2.18O.GL.bu.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R2.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="bu.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))

#Write the find.labeled.correction output tables to text files:
  #td.pos.resid results:
    write.table(R2.18O.GL.td.pos.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R2_18O_GL_td_pos_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.pos.resid.list$taxa.in, "qSIP_output/RM_DIM_R2_18O_GL_td_pos_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.pos.resid.list$taxa.out, "qSIP_output/RM_DIM_R2_18O_GL_td_pos_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.pos.resid.list$data.low.SD, "qSIP_output/RM_DIM_R2_18O_GL_td_pos_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #td.abs.resid results:
    write.table(R2.18O.GL.td.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R2_18O_GL_td_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R2_18O_GL_td_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R2_18O_GL_td_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.td.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R2_18O_GL_td_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #bu.abs.resid results:
    write.table(R2.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R2_18O_GL_bu_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.bu.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R2_18O_GL_bu_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.bu.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R2_18O_GL_bu_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R2.18O.GL.bu.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R2_18O_GL_bu_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)



#Find the best iteration:
  R2.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R2.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R2.18O.GL.td.pos.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R2.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R2_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=R2.18O.GL.td.pos.resid.best.iteration.list$best.iteration, highlight.col="magenta")

  R2.18O.GL.td.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R2.18O.GL.td.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R2.18O.GL.td.abs.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R2.18O.GL.td.abs.resid.list, filename="RM_DIM_GL_R2_18O_GL_td_abs_resid_plots", path="qSIP_output/Figures/", highlight=R2.18O.GL.td.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")

  R2.18O.GL.bu.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R2.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R2.18O.GL.bu.abs.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R2.18O.GL.bu.abs.resid.list, filename="RM_DIM_GL_R2_18O_GL_bu_abs_resid_plots", path="qSIP_output/Figures/", highlight=R2.18O.GL.bu.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")




###### Compare replicate #3 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:


#Iterate through the remaining taxa to create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa.
#And simultaneously create three more data frames: one that lists the taxa included and one the taxa excluded for each iteration, the function also returns the raw data filtered according to the specifiec SD thresholds.
#Note: the 'fit.norm.func' function calls in these functions slow them process down substantially (i.e., for ~60 taxa: from <1min without them to ~10min with them)
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest positive residual:
    system.time(R3.18O.GL.td.pos.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R3.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.pos.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest absolute value residual:
    system.time(R3.18O.GL.td.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R3.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  #Start with only the set of taxa having the lowest delta-WAD after imposing SD thresholds; iteratively add taxa with the next-smallest absolute value residual (this is effectively the same as 'td.pos.resid'):
    system.time(R3.18O.GL.bu.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R3.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="bu.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))

#Write the find.labeled.correction output tables to text files:
  #td.pos.resid results:
    write.table(R3.18O.GL.td.pos.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R3_18O_GL_td_pos_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.pos.resid.list$taxa.in, "qSIP_output/RM_DIM_R3_18O_GL_td_pos_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.pos.resid.list$taxa.out, "qSIP_output/RM_DIM_R3_18O_GL_td_pos_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.pos.resid.list$data.low.SD, "qSIP_output/RM_DIM_R3_18O_GL_td_pos_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #td.abs.resid results:
    write.table(R3.18O.GL.td.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R3_18O_GL_td_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R3_18O_GL_td_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R3_18O_GL_td_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.td.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R3_18O_GL_td_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #bu.abs.resid results:
    write.table(R3.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R3_18O_GL_bu_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.bu.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R3_18O_GL_bu_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.bu.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R3_18O_GL_bu_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R3.18O.GL.bu.abs.resid.list$data.low.SD, "qSIP_output/RM_DIM_R3_18O_GL_bu_abs_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)



#Find the best iteration:
  R3.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R3.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R3.18O.GL.td.pos.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R3.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_R3_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=R3.18O.GL.td.pos.resid.best.iteration.list$best.iteration, highlight.col="magenta")

  R3.18O.GL.td.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R3.18O.GL.td.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R3.18O.GL.td.abs.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R3.18O.GL.td.abs.resid.list, filename="RM_DIM_GL_R3_18O_GL_td_abs_resid_plots", path="qSIP_output/Figures/", highlight=R3.18O.GL.td.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")

  R3.18O.GL.bu.abs.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=R3.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  R3.18O.GL.bu.abs.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=R3.18O.GL.bu.abs.resid.list, filename="RM_DIM_GL_R3_18O_GL_bu_abs_resid_plots", path="qSIP_output/Figures/", highlight=R3.18O.GL.bu.abs.resid.best.iteration.list$best.iteration, highlight.col="magenta")



  R1.18O.GL.td.pos.resid.best.iteration.list$best.iteration
  R2.18O.GL.td.pos.resid.best.iteration.list$best.iteration
  R3.18O.GL.td.pos.resid.best.iteration.list$best.iteration

  R1.18O.GL.td.pos.nongrowers <- as.numeric(as.character(R1.18O.GL.td.pos.resid.list$taxa.in[, R1.18O.GL.td.pos.resid.best.iteration.list$best.iteration]))
  R1.18O.GL.td.pos.nongrowers <- R1.18O.GL.td.pos.nongrowers[!is.na(R1.18O.GL.td.pos.nongrowers)]
  R2.18O.GL.td.pos.nongrowers <- as.numeric(as.character(R2.18O.GL.td.pos.resid.list$taxa.in[, R2.18O.GL.td.pos.resid.best.iteration.list$best.iteration]))
  R2.18O.GL.td.pos.nongrowers <- R2.18O.GL.td.pos.nongrowers[!is.na(R2.18O.GL.td.pos.nongrowers)]
  R3.18O.GL.td.pos.nongrowers <- as.numeric(as.character(R3.18O.GL.td.pos.resid.list$taxa.in[, R3.18O.GL.td.pos.resid.best.iteration.list$best.iteration]))
  R3.18O.GL.td.pos.nongrowers <- R3.18O.GL.td.pos.nongrowers[!is.na(R3.18O.GL.td.pos.nongrowers)]

  R1.18O.GL.td.pos.nongrowers
  R2.18O.GL.td.pos.nongrowers
  R3.18O.GL.td.pos.nongrowers
  
  intersect(intersect(R1.18O.GL.td.pos.nongrowers, R1.18O.GL.td.pos.nongrowers), R3.18O.GL.td.pos.nongrowers)
  
  

#Create a function to extract the sequence of taxa added or removed at each iteration:
  get.seq.taxa.nums <- function(DATA){
    seq.nums <- gsub(pattern="taxon\\.(.*)", replacement="\\1", x=names(DATA), perl=TRUE)
    seq.nums[seq.nums == "none"] <- "0"
    as.numeric(seq.nums)
  }



#Get the sequence of taxa added or removed at each iteration:
  get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in)
  get.seq.taxa.nums(R1.18O.GL.td.abs.resid.list$taxa.in)
  get.seq.taxa.nums(R1.18O.GL.bu.abs.resid.list$taxa.in)

  get.seq.taxa.nums(R2.18O.GL.td.pos.resid.list$taxa.in)
  get.seq.taxa.nums(R2.18O.GL.td.abs.resid.list$taxa.in)
  get.seq.taxa.nums(R2.18O.GL.bu.abs.resid.list$taxa.in)

  get.seq.taxa.nums(R3.18O.GL.td.pos.resid.list$taxa.in)
  get.seq.taxa.nums(R3.18O.GL.td.abs.resid.list$taxa.in)
  get.seq.taxa.nums(R3.18O.GL.bu.abs.resid.list$taxa.in)

#Sanity check: sequence of taxa added or removed is the same (as it should be) within each algorithm:
  sum(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in) != get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.out))
  sum(get.seq.taxa.nums(R2.18O.GL.td.abs.resid.list$taxa.in) != get.seq.taxa.nums(R2.18O.GL.td.abs.resid.list$taxa.out))

#Compare the sequence of taxa added or removed between the 'td.pos.resid' and 'bu.abs.resid' algorithms:
  sum(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in)[2:length(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in))] != get.seq.taxa.nums(R1.18O.GL.bu.abs.resid.list$taxa.in)[length(get.seq.taxa.nums(R1.18O.GL.bu.abs.resid.list$taxa.in)):2])
  plot(x=get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in)[2:length(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in))], y=get.seq.taxa.nums(R1.18O.GL.bu.abs.resid.list$taxa.in)[length(get.seq.taxa.nums(R1.18O.GL.bu.abs.resid.list$taxa.in)):2], xlab="Top-down sequence", ylab="Bottom-up sequence")
  abline(a=0, b=1, col="red")
  #They are the same

#Compare the sequence of taxa removed between the 'td.pos.resid' and 'td.abs.resid' algorithms:
  sum(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in)[1:length(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in))] != get.seq.taxa.nums(R1.18O.GL.td.abs.resid.list$taxa.in)[1:length(get.seq.taxa.nums(R1.18O.GL.td.abs.resid.list$taxa.in))])
  plot(x=get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in)[1:length(get.seq.taxa.nums(R1.18O.GL.td.pos.resid.list$taxa.in))], y=get.seq.taxa.nums(R1.18O.GL.td.abs.resid.list$taxa.in)[1:length(get.seq.taxa.nums(R1.18O.GL.td.abs.resid.list$taxa.in))], xlab="Top-down sequence", ylab="Bottom-up sequence")
  abline(a=0, b=1, col="red")


graphics.off()




#(Doesn't work that well:)

###### Compare the mean of the three 18O replicates of the Grassland ecosystem to the mean of all (9) unlabeled replicates:

#Iterate through the remaining taxa to create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa.
#And simultaneously create three more data frames: one that lists the taxa included and one the taxa excluded for each iteration, the function also returns the raw data filtered according to the specifiec SD thresholds.
#Note: the 'fit.norm.func' function calls in these functions slow them process down substantially (i.e., for ~60 taxa: from <1min without them to ~10min with them)
  #Start with all data after imposing SD thresholds; iteratively remove the data point with the largest positive residual:
    system.time(mean.18O.GL.td.pos.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="lab.mean", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.pos.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))

#Write the find.labeled.correction output tables to text files:
  #td.pos.resid results:
    write.table(mean.18O.GL.td.pos.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_mean_18O_GL_td_pos_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(mean.18O.GL.td.pos.resid.list$taxa.in, "qSIP_output/RM_DIM_mean_18O_GL_td_pos_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(mean.18O.GL.td.pos.resid.list$taxa.out, "qSIP_output/RM_DIM_mean_18O_GL_td_pos_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(mean.18O.GL.td.pos.resid.list$data.low.SD, "qSIP_output/RM_DIM_mean_18O_GL_td_pos_resid_data_low_SD.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)

#Find the best iteration:
  mean.18O.GL.td.pos.resid.best.iteration.list <- select.best.iteration(putative.nongrower.metrics=mean.18O.GL.td.pos.resid.list$putative.nongrower.metrics, quantile.threshold=0.10)
  mean.18O.GL.td.pos.resid.best.iteration.list
  find.labeled.correction.plot(find.labeled.correction.list=mean.18O.GL.td.pos.resid.list, filename="RM_DIM_GL_mean_18O_GL_td_pos_resid_plots", path="qSIP_output/Figures/", highlight=mean.18O.GL.td.pos.resid.best.iteration.list$best.iteration, highlight.col="magenta")

#Get the sequence of taxa added at each iteration:
  get.seq.taxa.nums(mean.18O.GL.td.pos.resid.list$taxa.in)





length(intersect(taxa.in[,1], taxa.in2[,59]))


intersect(taxa.in[,44][!is.na(taxa.in[,44])], taxa.in2[,15][!is.na(taxa.in2[,15])]) == overlap.test$a3

library(VennDiagram)

overlap.test <- calculate.overlap(x=list("top.down"=taxa.in[,44][!is.na(taxa.in[,44])], "bottom.up"=taxa.in2[,15][!is.na(taxa.in2[,15])]))
overlap.test
graphics.off()
draw.pairwise.venn(area1=length(overlap.test$a1), area2=length(overlap.test$a2), cross.area=length(overlap.test$a3))











head(data.melted)

data.melted.corr <- data.melted

#Correct raw data for shifts (in unlabeled and in labeled):
  #Apply the shift to 'correct' the unlabeled data in data.melted:
  WAD.GL.norm.fit.parms.unlab <- WAD.GL.norm.fit.parms[WAD.GL.norm.fit.parms$shift.mean != 0 & !is.na(WAD.GL.norm.fit.parms$shift.mean),]
  row.names(WAD.GL.norm.fit.parms.unlab) <- 1:dim(WAD.GL.norm.fit.parms.unlab)[1]
  for (i in 1:dim(WAD.GL.norm.fit.parms.unlab)[1]){
      data.melted.corr$Density.g.ml[as.character(data.melted.corr$iso.treat.eco) == WAD.GL.norm.fit.parms.unlab$trt[i] & as.character(data.melted.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == WAD.GL.norm.fit.parms.unlab$trt[i], names(reps.by.trt) == WAD.GL.norm.fit.parms.unlab$rep[i]])] <- data.melted$Density.g.ml[as.character(data.melted$iso.treat.eco) == WAD.GL.norm.fit.parms.unlab$trt[i] & as.character(data.melted$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == WAD.GL.norm.fit.parms.unlab$trt[i], names(reps.by.trt) == WAD.GL.norm.fit.parms.unlab$rep[i]])] + WAD.GL.norm.fit.parms.unlab$shift.mean[i]
  }
  
  plot(data.melted.corr$Density.g.ml~data.melted$Density.g.ml)

  #Apply the shift to 'correct' the labeled data in data.melted:
  data.melted.corr$Density.g.ml[as.character(data.melted.corr$iso.treat.eco) == "18O.GL" & as.character(data.melted.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R1"])] <- data.melted$Density.g.ml[as.character(data.melted$iso.treat.eco) == "18O.GL" & as.character(data.melted$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R1"])] + R1.18O.GL.td.pos.resid.best.iteration.list$norm.correction
  data.melted.corr$Density.g.ml[as.character(data.melted.corr$iso.treat.eco) == "18O.GL" & as.character(data.melted.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R2"])] <- data.melted$Density.g.ml[as.character(data.melted$iso.treat.eco) == "18O.GL" & as.character(data.melted$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R2"])] + R2.18O.GL.td.pos.resid.best.iteration.list$norm.correction
  data.melted.corr$Density.g.ml[as.character(data.melted.corr$iso.treat.eco) == "18O.GL" & as.character(data.melted.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R3"])] <- data.melted$Density.g.ml[as.character(data.melted$iso.treat.eco) == "18O.GL" & as.character(data.melted$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R3"])] + R3.18O.GL.td.pos.resid.best.iteration.list$norm.correction

  plot(data.melted.corr$Density.g.ml~data.melted$Density.g.ml)






reps.by.trt

as.character(unlist(reps.by.trt[reps.by.trt$iso.treat.eco == WAD.GL.norm.fit.parms.unlab$trt[i],2:4]))










#Do first with uncorrected data, then correct the data and do it again:

#ALTER HOW THE 'SHIFT' IS APPLIED TO MATCH THE NEW SIGN CONVENTION


data.corr <- data
ncopies.orig <- ncopies

#Correct raw data for shifts (in unlabeled and in labeled):
  #Apply the shift to 'correct' the unlabeled data in data:
  WAD.GL.norm.fit.parms.unlab <- WAD.GL.norm.fit.parms[WAD.GL.norm.fit.parms$shift.mean != 0 & !is.na(WAD.GL.norm.fit.parms$shift.mean),]
  row.names(WAD.GL.norm.fit.parms.unlab) <- 1:dim(WAD.GL.norm.fit.parms.unlab)[1]
  for (i in 1:dim(WAD.GL.norm.fit.parms.unlab)[1]){
      data.corr$Density.g.ml[as.character(data.corr$iso.treat.eco) == WAD.GL.norm.fit.parms.unlab$trt[i] & as.character(data.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == WAD.GL.norm.fit.parms.unlab$trt[i], names(reps.by.trt) == WAD.GL.norm.fit.parms.unlab$rep[i]])] <- data$Density.g.ml[as.character(data$iso.treat.eco) == WAD.GL.norm.fit.parms.unlab$trt[i] & as.character(data$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == WAD.GL.norm.fit.parms.unlab$trt[i], names(reps.by.trt) == WAD.GL.norm.fit.parms.unlab$rep[i]])] + WAD.GL.norm.fit.parms.unlab$shift.mean[i]
  }
  

  #Apply the shift to 'correct' the labeled data in data:
  data.corr$Density.g.ml[as.character(data.corr$iso.treat.eco) == "18O.GL" & as.character(data.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R1"])] <- data$Density.g.ml[as.character(data$iso.treat.eco) == "18O.GL" & as.character(data$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R1"])] - R1.18O.GL.td.pos.resid.best.iteration.list$norm.correction
  data.corr$Density.g.ml[as.character(data.corr$iso.treat.eco) == "18O.GL" & as.character(data.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R2"])] <- data$Density.g.ml[as.character(data$iso.treat.eco) == "18O.GL" & as.character(data$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R2"])] - R2.18O.GL.td.pos.resid.best.iteration.list$norm.correction
  data.corr$Density.g.ml[as.character(data.corr$iso.treat.eco) == "18O.GL" & as.character(data.corr$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R3"])] <- data$Density.g.ml[as.character(data$iso.treat.eco) == "18O.GL" & as.character(data$Sample) == as.character(reps.by.trt[reps.by.trt$iso.treat.eco == "18O.GL", names(reps.by.trt) == "R3"])] - R3.18O.GL.td.pos.resid.best.iteration.list$norm.correction



#Calculate number of copies per uL, based on relative abundance and total number of copies per uL:
  ncopies <- data.corr$neat.avg.16S.copies*data.corr[,7:(ncol(data.corr)-1)]
  dim(ncopies)
  ncopies <- cbind(data.corr[,1:6], ncopies)  # add first 6 columns of data to ncopies
  dim(ncopies)
  head(ncopies)




#Tube-level density curves (all taxa lumped):
head(ncopies)

id.reps <- function(focal.tmt){
  focal.reps <- as.character(unique(ncopies$Sample[ncopies$iso.treat.eco == focal.tmt]))
  focal.reps  
}

select.rep <- function(focal.tmt, replicate.index){
  focal.reps <- id.reps(focal.tmt)
  indices <- ncopies$Sample %in% focal.reps[replicate.index]
  X <- ncopies$Density.g.ml[indices]
  Y <- ncopies$neat.avg.16S.copies[indices]
  list(focal.tmt=focal.tmt, focal.rep=focal.reps[replicate.index], X=X, Y=Y)
}

id.reps("16O.GL")
unlab.1 <- select.rep("16O.GL", 1)
unlab.2 <- select.rep("16O.GL", 2)
unlab.3 <- select.rep("16O.GL", 3)

id.reps("12C.GL")
unlab.4 <- select.rep("12C.GL", 1)
unlab.5 <- select.rep("12C.GL", 2)
unlab.6 <- select.rep("12C.GL", 3)

id.reps("12C_N.GL")
unlab.7 <- select.rep("12C_N.GL", 1)
unlab.8 <- select.rep("12C_N.GL", 2)
unlab.9 <- select.rep("12C_N.GL", 3)

id.reps("18O.GL")
lab.1 <- select.rep("18O.GL", 1)
lab.2 <- select.rep("18O.GL", 2)
lab.3 <- select.rep("18O.GL", 3)

#Density curves for all unlabeled replicates:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(unlab.1$Y~unlab.1$X, pch=21, cex=1.25, col="black", bg="green")
points(unlab.2$Y~unlab.2$X, pch=21, cex=1.25, col="black", bg="red")
points(unlab.3$Y~unlab.3$X, pch=21, cex=1.25, col="black", bg="yellow")
points(unlab.4$Y~unlab.4$X, pch=21, cex=1.25, col="black", bg="purple")
points(unlab.5$Y~unlab.5$X, pch=21, cex=1.25, col="black", bg="blue")
points(unlab.6$Y~unlab.6$X, pch=21, cex=1.25, col="black", bg="orange")
points(unlab.7$Y~unlab.7$X, pch=21, cex=1.25, col="black", bg="cyan")
points(unlab.8$Y~unlab.8$X, pch=21, cex=1.25, col="black", bg="magenta")
points(unlab.9$Y~unlab.9$X, pch=21, cex=1.25, col="black", bg="wheat")
abline(v=WAD.func(unlab.1$Y, unlab.1$X), cex=1.25, col="green", lwd=2)
abline(v=WAD.func(unlab.2$Y, unlab.2$X), cex=1.25, col="red", lwd=2)
abline(v=WAD.func(unlab.3$Y, unlab.3$X), cex=1.25, col="yellow", lwd=2)
abline(v=WAD.func(unlab.4$Y, unlab.4$X), cex=1.25, col="purple", lwd=2)
abline(v=WAD.func(unlab.5$Y, unlab.5$X), cex=1.25, col="blue", lwd=2)
abline(v=WAD.func(unlab.6$Y, unlab.6$X), cex=1.25, col="orange", lwd=2)
abline(v=WAD.func(unlab.7$Y, unlab.7$X), cex=1.25, col="cyan", lwd=2)
abline(v=WAD.func(unlab.8$Y, unlab.8$X), cex=1.25, col="magenta", lwd=2)
abline(v=WAD.func(unlab.9$Y, unlab.9$X), cex=1.25, col="wheat", lwd=2)

#Density curve for one unlabeled replicate:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(unlab.8$Y~unlab.8$X, pch=21, cex=1.25, col="black", bg="magenta")
abline(v=WAD.func(unlab.8$Y, unlab.8$X), cex=1.25, col="magenta", lwd=2)

#Density curve for one labeled replicate:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(lab.3$Y~lab.3$X, pch=21, cex=1.25, col="black", bg="brown")
abline(v=WAD.func(lab.2$Y, lab.2$X), cex=1.25, col="brown", lwd=2)

#Density curve for one labeled and one unlabeled replicate:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(unlab.8$Y~unlab.8$X, pch=21, cex=1.25, col="black", bg="magenta")
points(lab.3$Y~lab.3$X, pch=21, cex=1.25, col="black", bg="brown")
abline(v=WAD.func(unlab.8$Y, unlab.8$X), cex=1.25, col="magenta", lwd=2)
abline(v=WAD.func(lab.2$Y, lab.2$X), cex=1.25, col="brown", lwd=2)

#Density curves for two unlabeled replicates:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(unlab.4$Y~unlab.4$X, pch=21, cex=1.25, col="black", bg="purple")
points(unlab.8$Y~unlab.8$X, pch=21, cex=1.25, col="black", bg="magenta")
abline(v=WAD.func(unlab.4$Y, unlab.4$X), cex=1.25, col="purple", lwd=2)
abline(v=WAD.func(unlab.8$Y, unlab.8$X), cex=1.25, col="magenta", lwd=2)

#Density curves for all labeled replicates:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(lab.1$Y~lab.1$X, pch=21, cex=1.25, col="black", bg="gray")
points(lab.2$Y~lab.2$X, pch=21, cex=1.25, col="black", bg="brown")
points(lab.3$Y~lab.3$X, pch=21, cex=1.25, col="black", bg="darkgoldenrod2")
abline(v=WAD.func(lab.1$Y, lab.1$X), cex=1.25, col="gray", lwd=2)
abline(v=WAD.func(lab.2$Y, lab.2$X), cex=1.25, col="brown", lwd=2)
abline(v=WAD.func(lab.3$Y, lab.3$X), cex=1.25, col="darkgoldenrod2", lwd=2)

#Density curves for two labeled replicates:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(lab.2$Y~lab.2$X, pch=21, cex=1.25, col="black", bg="gray")
points(lab.3$Y~lab.3$X, pch=21, cex=1.25, col="black", bg="brown")
abline(v=WAD.func(lab.1$Y, lab.1$X), cex=1.25, col="gray", lwd=2)
abline(v=WAD.func(lab.2$Y, lab.2$X), cex=1.25, col="brown", lwd=2)

#Density curve for one labeled and one unlabaled replicate with labeled tube less than unlabeled tube!:
par(mai=c(1.02, 1.02, 0.22, 0.22))
XLIM <- c(min(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)), max(c(unlab.1$X, unlab.2$X, unlab.3$X, unlab.4$X, unlab.5$X, unlab.6$X, unlab.7$X, unlab.8$X, unlab.9$X, lab.1$X, lab.2$X, lab.3$X)))
YLIM <- c(min(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)), max(c(unlab.1$Y, unlab.2$Y, unlab.3$Y, unlab.4$Y, unlab.5$Y, unlab.6$Y, unlab.7$Y, unlab.8$Y, unlab.9$Y, lab.1$Y, lab.2$Y, lab.3$Y)))
plot(unlab.1$Y~unlab.1$X, type="n", pch=21, col="black", bg="green", xlim=XLIM, ylim=YLIM, xlab="Density g/ml", ylab="16S copies", cex=1.25, cex.axis=1.5, cex.lab=1.8)
points(unlab.4$Y~unlab.4$X, pch=21, cex=1.25, col="black", bg="purple")
points(lab.2$Y~lab.2$X, pch=21, cex=1.25, col="black", bg="gray")
abline(v=WAD.func(lab.1$Y, lab.1$X), cex=1.25, col="gray", lwd=2)
abline(v=WAD.func(unlab.4$Y, unlab.4$X), cex=1.25, col="purple", lwd=2)















#For corrected data:

#Calculate number of copies per uL, based on relative abundance and total number of copies per uL:
  ncopies.corr <- data.corr$neat.avg.16S.copies*data.corr[,7:(ncol(data.corr)-1)]
  dim(ncopies.corr)
  ncopies.corr <- cbind(data.corr[,1:6], ncopies.corr)  # add first 6 columns of data to ncopies.corr
  dim(ncopies.corr)
  head(ncopies.corr)

#Melt data into long format by tube, sample, tmt, rep, fraction, DNA conc, and density;
#Do this for copies.ul and for relative abundance, which is just our data file. Merge these to into 1 masterfile: data.corr.melted
  ncopies.corr.melted <- melt(ncopies.corr, id=c("Sample", "fraction", "iso.treat.eco", "neat.avg.16S.copies", "Density.g.ml", "DNA.ng.ul"), measure.vars=as.character(1:length(taxa.id$taxon)), variable.name="taxon", value.name="copies.ul")
  rel.abundance.corr.melted <- melt(data.corr, id=c("Sample", "fraction", "iso.treat.eco", "neat.avg.16S.copies", "Density.g.ml", "DNA.ng.ul"), measure.vars=as.character(1:length(taxa.id$taxon)), variable.name="taxon", value.name="rel.abundance")
  data.corr.melted <- merge(ncopies.corr.melted, rel.abundance.corr.melted)
  head(data.corr.melted)

#Merge taxa data and reorder data frame by taxon and SampleID AND FRACTION
  data.corr.melted <- merge(data.corr.melted, taxa.id)
  data.corr.melted <- data.corr.melted[order(data.corr.melted$taxon, data.corr.melted$Sample, data.corr.melted$fraction),]
  row.names(data.corr.melted) <- 1:dim(data.corr.melted)[1]     ####BJK - RENAME OBSERVATIONS TO BE SEQUENTIAL
  head(data.corr.melted)



#Calculate WADs for each tube and taxon (Grassland only):
  data.corr.melted.GL <- data.corr.melted[data.corr.melted$iso.treat.eco %in% c("12C_18O_N.GL", "12C_18O.GL", "12C_N.GL", "12C.GL", "13C_N.GL", "13C.GL", "16O.GL", "18O.GL"),]
  data.corr.melted.GL$taxon <- factor(data.corr.melted.GL$taxon)
  data.corr.melted.GL$Sample <- factor(data.corr.melted.GL$Sample)
  data.corr.melted.GL$iso.treat.eco <- factor(data.corr.melted.GL$iso.treat.eco)
  row.names(data.corr.melted.GL) <- 1:dim(data.corr.melted.GL)[1]
  WAD.by.taxon.GL.corr <- WAD.by.taxon.func(X=data.corr.melted.GL, vars=c("taxon", "Density.g.ml", "copies.ul", "Sample", "iso.treat.eco"))
  #Look at the results:
    names(WAD.by.taxon.GL.corr)          #names of the two data frames in the output list
    head(WAD.by.taxon.GL.corr$obs.wads)  #looking at the head of the first data frame
    head(WAD.by.taxon.GL.corr[[1]])      #another way to look at the head of the first data frame
    WAD.by.taxon.GL.corr$reps.by.trt     #looking at the head of the second data frame
    WAD.by.taxon.GL.corr[[2]]            #another way to look at the head of the second data frame

  #Quick and dirty look at the level of replication among treatments and the occurrences of data for taxa in tubes 
    table(data.corr.melted.GL$iso.treat.eco, data.corr.melted.GL$Sample)
    table(data.corr.melted.GL$taxon, data.corr.melted.GL$Sample)


#Plot WADs for each taxon and treatment:
  graphics.off()
  pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_corrected_plots.pdf", width=6, height=11)
  WAD.SE.by.taxon.GL.corr <- WAD.by.taxon.plot(LIST=WAD.by.taxon.GL.corr, percentile=0.95)
  dev.off()
  #look at the head of the output data frame:
    head(WAD.SE.by.taxon.GL.corr)


#Spot-checking that SE's match up with observations:
  WAD.by.taxon.GL.corr$reps.by.trt
  head(WAD.by.taxon.GL.corr$obs.wads)
  head(WAD.SE.by.taxon.GL.corr)
  sum(as.numeric(apply(WAD.by.taxon.GL.corr$obs.wads[,16:18], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL.corr[,2], na.rm=TRUE)
  sum(as.numeric(apply(WAD.by.taxon.GL.corr$obs.wads[,c(12,14,15)], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL.corr[,3], na.rm=TRUE)
  sum(as.numeric(apply(WAD.by.taxon.GL.corr$obs.wads[,c(2,13,19)], 1, function(x) sd(x)/sqrt(sum(!is.na(x))))) != WAD.SE.by.taxon.GL.corr[,8], na.rm=TRUE)



#Select the data for the tube-offset visualization:
LIST=WAD.by.taxon.GL.corr
treatments=c("16O.GL", "12C.GL", "12C_N.GL", "18O.GL")

obs.wads.by.taxon <- LIST[[1]]
reps.by.trt <- LIST[[2]]

reps.by.trt <- reps.by.trt[reps.by.trt$iso.treat.eco %in% treatments,]
  reps.by.trt$iso.treat.eco <- factor(reps.by.trt$iso.treat.eco)
  reps.by.trt$R1 <- factor(reps.by.trt$R1)
  reps.by.trt$R2 <- factor(reps.by.trt$R2)
  reps.by.trt$R3 <- factor(reps.by.trt$R3)

curr.data <- cbind(taxon=obs.wads.by.taxon[,1], obs.wads.by.taxon[,names(obs.wads.by.taxon) %in% as.character(unlist(reps.by.trt[,2:4]))])


#Remove any taxon that does not occur in all 12 tubes:
curr.data <- curr.data[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == 0, ]
curr.data$taxon <- factor(curr.data$taxon)


#Unsorted line graph of WADs -- taxon numbers are the same across tubes -- (all replicates: 4 trts * 3 reps/trt = 12 tubes):
#####{
graphics.off()
dev.new(width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="green")           #R1
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="red")             #R2
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="yellow")         #R3
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="green")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="red")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="yellow")
#12C.GL
  # points(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="purple")         #R1
  # points(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="blue")           #R2
  # points(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="orange")         #R3
  lines(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), col="purple")
  lines(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), col="blue")
  lines(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), col="orange")
#12C_N.GL
  # points(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="cyan")            #R1
  # points(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="magenta")         #R2
  # points(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="wheat")           #R3
  lines(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), col="cyan")
  lines(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), col="magenta")
  lines(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), col="wheat")
#18O.GL
  # points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="gray")            #R1
  # points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="brown")           #R2
  # points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="darkgoldenrod2")  #R3
  lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="gray")
  lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="brown")
  lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="darkgoldenrod2")
#####}


#Unsorted line graph of WADs -- taxon numbers are the same across tubes -- (only 16O & 18O replicates: 2 trts * 3 reps/trt = 6 tubes):
#(note: 16O reps are all black in this plot)
#####{
graphics.off()
dev.new(width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")         #R1
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")         #R2
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")        #R3
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="black")
#18O.GL
# points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="gray")            #R1
# points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="brown")           #R2
# points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="darkgoldenrod2")  #R3
lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="gray")
lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="brown")
lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="darkgoldenrod2")
#####}


graphics.off()


#Find the rank-order of taxa in each tube (ranked by WAD) & add this info to the dataframe of WADs by tube (creates a new dataframe with WADs & ranks):
curr.num.reps <- dim(reps.by.trt)[1] * (dim(reps.by.trt)[2]-1)
rep.orders <- data.frame(matrix(NA, nrow=dim(curr.data)[1], ncol=curr.num.reps))
counter <- 1
for (i in 1:length(treatments)){
  for (j in 1:(dim(reps.by.trt)[2]-1)){
    d <- curr.data[, names(curr.data) == as.character(reps.by.trt[reps.by.trt[,1] == treatments[i], 1+j])]
    o <- order(d)
    r <- d[o]
    s <- order(r)
    rep.orders[,counter] <- s[order(o)]
    names(rep.orders)[counter] <- paste(names(reps.by.trt)[1+j], as.character(treatments[i]), "order", sep=".")
    counter <- counter+1
  }
}
curr.data.orders <- data.frame(rep.orders, curr.data)
names(curr.data.orders) <- c(names(rep.orders), names(curr.data))
for (i in 2:dim(curr.data)[2]){
  rep.name <- as.character(names(reps.by.trt[2:dim(reps.by.trt)[2]])[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 2, sum) == 1])
  tmt.name <- as.character(reps.by.trt[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 1, sum) == 1, 1])
  names(curr.data.orders)[curr.num.reps+i] <- paste(rep.name, tmt.name, sep=".")
}
head(curr.data.orders)


#Select the (unlabeled) treatments to include in a global average:
tmts.to.average <- c("16O.GL", "12C.GL", "12C_N.GL")


#Get the rank-order of taxa according to mean WAD across reps & add this to the dataframe:
d <- curr.data[, as.character(names(curr.data)) %in% as.character(unlist(reps.by.trt[reps.by.trt[,1] %in% tmts.to.average, 2:dim(reps.by.trt)[2]]))]
m <- apply(d, 1, mean, na.rm=TRUE)
o <- order(m)
r <- m[o]
s <- order(r)
mean.order <- s[order(o)]
assign(x=paste("mean", "WAD", "order", sep="."), value=mean.order)
curr.data.orders <- data.frame(mean.WAD.order, curr.data.orders)
head(curr.data.orders)


#Verify that there are no longer any missing taxa from tubes in the full dataset:
apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum)   #The number of replicates in curr.data for which a given taxon does not occur
sort(apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum))   #The number of replicates in curr.data for which a given taxon does not occur
curr.data$taxon[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == dim(curr.data)[2]-1]   #Those taxa that do not occur in any of the replicates of curr.data


#Verify that there are no longer any missing taxa from tubes in only the subset of unlabeled treatments:
tmts.to.average.col.names <- c(paste("R1", tmts.to.average, sep="."), paste("R2", tmts.to.average, sep="."), paste("R3", tmts.to.average, sep="."))
WADs.unlabeled.GL <- curr.data.orders[, names(curr.data.orders) %in% tmts.to.average.col.names]
sort(apply(WADs.unlabeled.GL, 1, function(x) sum(is.na(x))))


#Resorted graph of WADs -- taxon numbers are NOT the same across tubes -- (all replicates: 4 trts * 3 reps/trt = 12 tubes):
#####{
graphics.off()
dev.new(width=6, height=7.74)
# pdf(file="qSIP_output/WAD_by_taxon_corrected_resorted_tube_plots.pdf", width=6, height=11)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$R2.16O.GL.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$R3.16O.GL.order, pch=21, cex=0.7, col="black", bg="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$R1.12C.GL.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$R2.12C.GL.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$R3.12C.GL.order, pch=21, cex=0.7, col="black", bg="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$R1.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$R2.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$R3.12C_N.GL.order, pch=21, cex=0.7, col="black", bg="wheat")
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$R1.18O.GL.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$R2.18O.GL.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$R3.18O.GL.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
#####}



#Fit a normal cdf to all unlabeled WADs arranged according to mean WAD across reps:
#There are two possible ways of doing this; the second one yields crazy-high variance:
  # (1) Normal cdf fit to the mean of all unlabeled data (takes a few minutes to compute):
  new.order <- order(curr.data.orders$mean.WAD.order)
  WADs.unlabeled.GL.norm.fit <- fit.norm.func(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], z=curr.data.orders$mean.WAD.order[new.order]/max(curr.data.orders$mean.WAD.order), CI=0.90)
  WADs.unlabeled.GL.norm.fit
  # (2) Normal cdf fit to all unlabeled data points (takes a few minutes to compute):
  WADs.unlabeled.GL.norm.fit.all <- fit.norm.func(x=as.numeric(unlist(WADs.unlabeled.GL)), z=rep(curr.data.orders$mean.WAD.order[new.order], 9)/max(curr.data.orders$mean.WAD.order), CI=0.90)
  WADs.unlabeled.GL.norm.fit.all


#Sorted graph of WADs -- taxon numbers are the same across tubes -- (only 16O replicates: 3 trts * 3 reps/trt = 9 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_unlabeled_corrected_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="wheat")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)
  

#Sorted graph of WADs -- taxon numbers are the same across tubes -- (only 18O replicates: 1 trt * 3 reps/trt = 3 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_labeled_corrected_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Sorted graph of WADs -- taxon numbers are the same across tubes -- (16O & 18O replicates: 4 trts * 3 reps/trt = 12 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_all_tube_corrected_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$R1.16O.GL.order, type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
mtext("Taxon", side=2, line=2.4, cex=0.75)
#16O.GL
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="wheat")
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.WAD.order)
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(WADs.unlabeled.GL, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
  y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit$mean, sd=WADs.unlabeled.GL.norm.fit$stdev)*max(curr.data.orders$mean.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(WADs.unlabeled.GL), max(WADs.unlabeled.GL), 0.000001)
#   y <- pnorm(q=x, mean=WADs.unlabeled.GL.norm.fit.all$mean, sd=WADs.unlabeled.GL.norm.fit.all$stdev)*max(curr.data.orders$mean.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)
  

graphics.off()

























#_______________________________________________________________
#Normal cdf scratch:

Z <- (1:length(X))/length(X)
plot(Z~X[order(X)])
plot(ecdf(X))
points(x=X[order(X)], y=Z, pch=21, col="black", bg="green", cex=0.75)
plot(density(X))

X.df <- data.frame(X=X, order=order(X))
X.df <- X.df[order(X.df$X),]

plot(x=sort(X), y=(1:length(X))/length(X))

fit.norm.func(x=sort(X), z=(1:length(X))/length(X), CI=0.90)
#_______________________________________________________________































#Scratch code:________________________________________________________________________________________________________________________________________________________________________



# NEXT:
# 1) remove some of the taxa in the 'positive tail' of the distribution of WAD-shifts in a labeled tube (i.e., remove putative growing taxa)
# 2) calculate the offset of the remaining taxa in the labeled tube relative to the global unlabeled mean (above) by fitting a normal distribution & calculating the difference in the mean parameters
# 3) apply the offset to the remaining taxa
# 4) fit a normal distribution to the remaining taxa that now have 'corrected WADS'
# 5) from this fitted distribution, calculate the mean, stdev, NLL (or some other measure of goodness of fit that accounts for smaller sample size)
# 6) compare these metrics to those of the corrected, unlabeled tubes (see the dataframes above: 'WAD.GL.norm.fit.parms' OR 'WAD.GL.norm.fit.parms.unlab')
# 7) repeat 1-7 until the best fit is found
# 8) apply the best-fit







# 3 steps:
# 1) error/noise filtering
# 2) distribution fitting
# 3) offset correction
#
#
# fit only to HQ data then apply to all taxa


# Subset, correct, fit, assess 'error', repeat







#See nascent, yet uncompleted function 'WAD.by.taxon.tube.plot' in this folder: /Users/bk/Research/Projects/SIP_Modeling/Data&Analysis/Mau_Data&Analysis/Dimensions qSIP :

source("WAD.by.taxon.tube.plot.R")
WAD.by.taxon.tube.plot(LIST=WAD.by.taxon.GL, treatments=c("16O.GL", "12C.GL", "12C_N.GL", "18O.GL"))

WAD.by.taxon.tube.plot <- function(LIST, treatments){











#All 32 treatment codes:
    # "12C_18O_N.GL" "12C_18O_N.MC" "12C_18O_N.PJ" "12C_18O_N.PP" "12C_18O.GL"   "12C_18O.MC"
    # "12C_18O.PJ"   "12C_18O.PP"   "12C_N.GL"     "12C_N.MC"     "12C_N.PJ"     "12C_N.PP"
    # "12C.GL"       "12C.MC"       "12C.PJ"       "12C.PP"       "13C_N.GL"     "13C_N.MC"
    # "13C_N.PJ"     "13C_N.PP"     "13C.GL"       "13C.MC"       "13C.PJ"       "13C.PP"
    # "16O.GL"       "16O.MC"       "16O.PJ"       "16O.PP"       "18O.GL"       "18O.MC"
    # "18O.PJ"       "18O.PP"



#Save workspace:
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/RM_DIM_01/.RData", envir=.GlobalEnv)



