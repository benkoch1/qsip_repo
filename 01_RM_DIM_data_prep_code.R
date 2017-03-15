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
    WAD.by.taxon.GL$reps.by.trt     #looking at the head of the second data frame
    WAD.by.taxon.GL[[2]]            #another way to look at the head of the second data frame
  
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
  x.min <- min(curr.data.corr[,27:dim(curr.data.corr)[2]], na.rm=TRUE)
  x.max <- max(curr.data.corr[,27:dim(curr.data.corr)[2]], na.rm=TRUE)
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
# -which algorithm(s)?  - do a few to make sure they converge (not a huge priority, though)
#
# -automate the selection of non-growing taxa: choose lowest 5% of SD diff and slope/intercept; then choose maximum overlapping set (intersection); do this for tube 1, 2, 3, then calculate intersection
#
# -ultimately, function will: feed in set of labeled and unlabeled tubes; it will calculate and apply the correction and spit out corrected density







#Function to create the 'curr.data.corr' data frame:







my.fn.1 <- function(a=2, b=4, c=3, d=16, e=10){
  environment(my.fn.2) <- environment()
  my.df <- data.frame(a=rep(a, e), b=rep(b, e))
  my.fn.2()
  # my.fn.3()
  # list(my.df, alt.df, alt.df.2)
    list(my.df, alt.df)
}
my.fn.2 <- function(){
  environment(my.fn.3) <- environment(my.fn.1) <- environment()
  alt.df <- my.df*2
}
my.fn.3 <- function(){
  alt.df.2 <- alt.df/3
}

my.fn.1(a=2, b=4, c=3, d=16, e=10)



# DATA=curr.data.corr
# lab.replicate="R1.18O.GL"
# unlab.corr.names=unlab.corr.names
# lab.names=lab.names
# method="td.pos.resid"
# unlab.SD.percentile=0.5
# lab.SD.percentile=0.5
# min.num.nongrowers=10


source("qSIP_repo/find.labeled.correction.R")            #find.labeled.correction
source("qSIP_repo/td.pos.resid.R")                       #td.pos.resid
source("qSIP_repo/td.abs.resid.R")                       #td.abs.resid
source("qSIP_repo/bu.abs.resid.R")                       #bu.abs.resid

#Iterate through the remaining taxa to create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa.
#And simultaneously create two more data frames: one that lists the taxa included and one the taxa excluded for each iteration
  system.time(R1.18O.GL.td.pos.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.pos.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  system.time(R1.18O.GL.td.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="td.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))
  system.time(R1.18O.GL.bu.abs.resid.list <- find.labeled.correction(DATA=curr.data.corr, lab.replicate="R1.18O.GL", unlab.corr.names=unlab.corr.names, lab.names=lab.names, method="bu.abs.resid", unlab.SD.percentile=0.5, lab.SD.percentile=0.5, min.num.nongrowers=10))

#Write the find.labeled.correction output tables to text files:
  #td.pos.resid results:
    write.table(R1.18O.GL.td.pos.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.pos.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.pos.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_td_pos_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #td.abs.resid results:
    write.table(R1.18O.GL.td.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.td.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_td_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  #bu.abs.resid results:
    write.table(R1.18O.GL.bu.abs.resid.list$putative.nongrower.metrics, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_putative_nongrower_metrics.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.bu.abs.resid.list$taxa.in, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_taxa_in.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
    write.table(R1.18O.GL.bu.abs.resid.list$taxa.out, "qSIP_output/RM_DIM_R1_18O_GL_bu_abs_resid_taxa_out.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)





###### Compare replicate #1 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:
###### Start with all data; iteratively remove the data point with the largest positive residual:


#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in unlabeled WAD:
unlab.SD.percentile <- 0.5

#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in labeled WAD:
lab.SD.percentile <- 0.5

#Set the minimum number of taxa that can remain after excluding putative growers:
min.num.nongrowers <- 10

#Calculate the mean and SD of WAD for each taxon across all unlabeled tubes:
curr.data.corr$unlab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, mean)
curr.data.corr$unlab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, sd)

#Calculate the mean and SD of WAD for each taxon across all labeled (18O) tubes:
curr.data.corr$lab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, mean)
curr.data.corr$lab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, sd)

#Apply the specified unlabeled percentile to set the threshold SD:
unlab.SD.threshold <- quantile(curr.data.corr$unlab.SD, unlab.SD.percentile)

#Exclude all taxa that have SD for WADs across all unlabeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.corr[curr.data.corr$unlab.SD <= unlab.SD.threshold,]

#Apply the specified labeled percentile to set the threshold SD:
lab.SD.threshold <- quantile(curr.data.corr$lab.SD, lab.SD.percentile)

#Exclude all taxa that have SD for WADs across all labeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.lowSD[curr.data.lowSD$lab.SD <= lab.SD.threshold,]


graphics.off()

#Create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa:
#And simultaneously create two more data frames: one that lists the taxa included and one the taxa excluded for each iteration
#Note: the three 'fit.norm.func' function calls slow this down a lot (i.e., from <1min to ~10min with ~60 taxa)
putative.nongrower.metrics <- data.frame(matrix(NA, 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers, 29))
names(putative.nongrower.metrics) <- c("next.taxon.dropped", "N", "mean.X", "sd.X", "norm.mean.X", "norm.sd.X", "norm.NLL.X", "fixed.intercept", "fixed.slope", "fixed.correl", "fixed.r2", "fixed.r2.adj", "fixed.resid.intercept", "fixed.resid.slope", "fixed.mean.Y", "fixed.sd.Y", "fixed.norm.mean.Y", "fixed.norm.sd.Y", "fixed.norm.NLL.Y", "corr.free.intercept", "corr.free.slope", "corr.free.correl", "corr.free.r2", "corr.free.r2.adj", "corr.free.mean.Y", "corr.free.sd.Y", "corr.free.norm.mean.Y", "corr.free.norm.sd.Y", "corr.free.norm.NLL.Y")
taxa.in <- taxa.out <- data.frame(matrix(NA, dim(curr.data.lowSD)[1], 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers))
X <- curr.data.lowSD$unlab.mean
Y <- curr.data.lowSD$R1.18O.GL
TAX <- curr.data.lowSD$taxon
mod1 <- lm(I(Y-1*X)~1)         #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
for (j in 0:(dim(curr.data.lowSD)[1] - min.num.nongrowers)){
  if (j == 0){
    nxt.index.to.drop <- 0
    indices.to.keep <- 1:length(Y)
    putative.nongrower.metrics$next.taxon.dropped[j+1] <- names(taxa.out)[j+1] <- names(taxa.in)[j+1] <- "none"
    taxa.out[j+1,(j+1):dim(taxa.out)[2]] <- rep(NA, dim(taxa.out)[2]-j)
    X <- X[indices.to.keep]
    Y <- Y[indices.to.keep]
    TAX <- TAX[indices.to.keep]
    taxa.in[1:length(TAX),j+1] <- as.character(TAX)
    taxa.in[,j+1] <- factor(as.character(taxa.in[,j+1]))
    taxa.out[,j+1] <- factor(as.character(taxa.out[,j+1]))
  } else if (j != 0){
    nxt.index.to.drop <- which(as.numeric(resid(mod1)) == max(as.numeric(resid(mod1))))
    indices.to.keep <- which(as.numeric(resid(mod1)) < max(as.numeric(resid(mod1))))
    putative.nongrower.metrics$next.taxon.dropped[j+1] <- as.character(TAX[nxt.index.to.drop])
    names(taxa.out)[j+1] <- names(taxa.in)[j+1] <- paste("taxon.", as.character(TAX[nxt.index.to.drop]), sep="")
    taxa.out[j+1,(j+1):dim(taxa.out)[2]] <- rep(as.character(TAX[nxt.index.to.drop]), dim(taxa.out)[2]-j)
    X <- X[indices.to.keep]
    Y <- Y[indices.to.keep]
    TAX <- TAX[indices.to.keep]
    taxa.in[1:length(TAX),j+1] <- as.character(TAX)
    taxa.in[,j+1] <- factor(as.character(taxa.in[,j+1]))
    taxa.out[,j+1] <- factor(as.character(taxa.out[,j+1]))
  }
  norm.fit.X <- fit.norm.func(x=sort(X), z=(1:length(X))/length(X), CI=0.90)                        #fit normal cdf
  norm.fit.Y <- fit.norm.func(x=sort(Y), z=(1:length(Y))/length(Y), CI=0.90)                        #fit normal cdf
  mod1 <- lm(I(Y-1*X)~1)                                                                            #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  Y.corr <- Y - (norm.fit.Y$mean - norm.fit.X$mean)                                                 #correct the labeled WADs using the difference in normal-fitted means of putative nongrowing taxa in labeled tubes and unlabeled tubes
  # Y.corr <- Y - as.numeric(coef(mod1))                                                              #correct the labeled WADs using the intercept term from the regression with fixed slope of 1
  norm.fit.Y.corr <- fit.norm.func(x=sort(Y.corr), z=(1:length(Y.corr))/length(Y.corr), CI=0.90)    #fit normal cdf
  mod1.resid <- lm(as.numeric(resid(mod1))~X)                                                       #regression of residuals on x-values
  mod2 <- lm(Y.corr~X)                                                                              #free intercept and slope of 'corrected' data
  putative.nongrower.metrics$N[j+1] <- length(Y)
  putative.nongrower.metrics$mean.X[j+1] <- mean(X)                                                 #empirical mean
  putative.nongrower.metrics$sd.X[j+1] <- sd(X)                                                     #empirical sd
  putative.nongrower.metrics$norm.mean.X[j+1] <- norm.fit.X$mean                                    #fitted normal distribution mean
  putative.nongrower.metrics$norm.sd.X[j+1] <- norm.fit.X$stdev                                     #fitted normal distribution sd
  putative.nongrower.metrics$norm.NLL.X[j+1] <- norm.fit.X$NLL                                      #NLL of fitted normal distribution
  putative.nongrower.metrics$fixed.intercept[j+1] <- as.numeric(coef(mod1))
  putative.nongrower.metrics$fixed.slope[j+1] <- 1
  putative.nongrower.metrics$fixed.correl[j+1] <- cor(X, Y)
  Y.hats <- X+as.numeric(coef(mod1))
  fixed.r2 <- 1-(sum((Y-Y.hats)^2)/sum((Y-mean(Y))^2))
  putative.nongrower.metrics$fixed.r2[j+1] <- fixed.r2
  putative.nongrower.metrics$fixed.r2.adj[j+1] <- 1-(((1-fixed.r2)*(length(Y)-1))/(length(Y)-length(coef(mod1))-1))
  putative.nongrower.metrics$fixed.resid.intercept[j+1] <- as.numeric(coef(mod1.resid)[1])          #intercept of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics$fixed.resid.slope[j+1] <-  as.numeric(coef(mod1.resid)[2])             #slope of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics$fixed.mean.Y[j+1] <- mean(Y)                                           #empirical mean
  putative.nongrower.metrics$fixed.sd.Y[j+1] <- sd(Y)                                               #empirical sd
  putative.nongrower.metrics$fixed.norm.mean.Y[j+1] <- norm.fit.Y$mean                              #fitted normal distribution mean
  putative.nongrower.metrics$fixed.norm.sd.Y[j+1] <- norm.fit.Y$stdev                               #fitted normal distribution sd
  putative.nongrower.metrics$fixed.norm.NLL.Y[j+1] <- norm.fit.Y$NLL                                #NLL of fitted normal distribution
  putative.nongrower.metrics$corr.free.intercept[j+1] <- as.numeric(coef(mod2))[1]
  putative.nongrower.metrics$corr.free.slope[j+1] <- as.numeric(coef(mod2))[2]
  putative.nongrower.metrics$corr.free.correl[j+1] <- cor(X, Y.corr)
  putative.nongrower.metrics$corr.free.r2[j+1] <- summary(mod2)$r.squared
  putative.nongrower.metrics$corr.free.r2.adj[j+1] <- summary(mod2)$adj.r.squared
  putative.nongrower.metrics$corr.free.mean.Y[j+1] <- mean(Y.corr)                                  #empirical mean
  putative.nongrower.metrics$corr.free.sd.Y[j+1] <- sd(Y.corr)                                      #empirical sd
  putative.nongrower.metrics$corr.free.norm.mean.Y[j+1] <- norm.fit.Y.corr$mean                     #fitted normal distribution mean
  putative.nongrower.metrics$corr.free.norm.sd.Y[j+1] <- norm.fit.Y.corr$stdev                      #fitted normal distribution sd
  putative.nongrower.metrics$corr.free.norm.NLL.Y[j+1] <- norm.fit.Y.corr$NLL                       #NLL of fitted normal distribution
}


#Write the output tables to text files:
  write.table(putative.nongrower.metrics, "qSIP_output/RM_DIM_putative_nongrower_metrics_test1.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.in, "qSIP_output/RM_DIM_taxa_in_test1.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.out, "qSIP_output/RM_DIM_taxa_out_test1.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Plots of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the highest positive residula is removed at a time:
#Black line = regression line with a fixed slope of 1 and a fitted intercept term
#Blue line = 1:1 line (the expected relationship after correcting for the offset - i.e., the intercept term in the fixed slope=1 regression above - assuming all growers have been removed from the dataset)
#Red dotted line = regression line (with fitted intercept and slope terms) of the offset-corrected data
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics)[1]){
  X.plot <- curr.data.lowSD$unlab.mean[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics$next.taxon.dropped[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics$next.taxon.dropped[1:j])]
  if (j == 1){
    XLIM <- YLIM <- c(min(c(X.plot, Y.plot)), max(c(X.plot, Y.plot)))
  }
  plot(x=X.plot, y=Y.plot, xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics$next.taxon.dropped[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(a=0, b=1, col="blue", lwd=2)
  abline(a=putative.nongrower.metrics$fixed.intercept[j], b=putative.nongrower.metrics$fixed.slope[j], col="black", lwd=2)
  abline(a=putative.nongrower.metrics$corr.free.intercept[j], b=putative.nongrower.metrics$corr.free.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Plots of residuals of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the highest positive residual is removed at a time:
#Black line = predicted mean line (residual=0)
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot_resid.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				     #set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics)[1]){
  X.plot <- curr.data.lowSD$unlab.mean[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics$next.taxon.dropped[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics$next.taxon.dropped[1:j])]
  mod.temp <- lm(I(Y.plot-1*X.plot)~1)                       #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  resid.mod.temp <- lm(as.numeric(resid(mod.temp))~X.plot)   #regression of residuals on x-values (unabeled mean WAD)
  if (j == 1){
    XLIM <- c(min(X.plot), max(X.plot))    
    YLIM <- c(min(as.numeric(resid(mod.temp))), max(as.numeric(resid(mod.temp))))
  }
  plot(x=X.plot, y=as.numeric(resid(mod.temp)), xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Resifual of labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics$next.taxon.dropped[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(h=0, col="black", lwd=2)
  abline(a=putative.nongrower.metrics$fixed.resid.intercept[j], b=putative.nongrower.metrics$fixed.resid.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)




#Assessing the fit of this algorithm (above) for identifying non-growers:


head(putative.nongrower.metrics)

#N vs row:
plot(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$N, xlab="Row", ylab="N")

#Compare the two ways to correct WADS in labeled tubes:
#Note that (putative.nongrower.metrics$fixed.mean.Y - putative.nongrower.metrics$mean.X) ...is equal to... putative.nongrower.metrics$fixed.intercept
intercept.correction <- putative.nongrower.metrics$fixed.intercept
norm.correction <- (putative.nongrower.metrics$fixed.norm.mean.Y - putative.nongrower.metrics$norm.mean.X)
XLIM <- YLIM <- c(min(c(intercept.correction, norm.correction)), max(c(intercept.correction, norm.correction)))
plot(x=intercept.correction, y=norm.correction, xlim=XLIM, ylim=YLIM)
arrows(x0=intercept.correction[1:(length(intercept.correction)-1)], y0=norm.correction[1:(length(norm.correction)-1)], x1=intercept.correction[2:length(intercept.correction)], y1=norm.correction[2:length(norm.correction)], lwd=1, length=0.025, angle=30, code=2, col="blue")
abline(a=0, b=1)

#Correlation vs row:
plot(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.correl, xlab="Row", ylab="Correlation coefficient")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.correl, pch=21, col="black", bg="green")
# fixed.correl is the same as corr.free.correl

#R2 vs row:
plot(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.r2, xlab="Row", ylab="R2")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.r2, pch=21, col="black", bg="green")

#Adjusted R2 vs row:
plot(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.r2.adj, xlab="Row", ylab="Adjusted R2")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.r2.adj, pch=21, col="black", bg="green")

#Slope vs row:
YLIM <- c(min(c(putative.nongrower.metrics$fixed.slope, putative.nongrower.metrics$corr.free.slope)), max(c(putative.nongrower.metrics$fixed.slope, putative.nongrower.metrics$corr.free.slope)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Slope")
abline(h=1)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.slope, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.slope, pch=21, col="black", bg="green")

#***Intercept vs row:
YLIM <- c(min(c(putative.nongrower.metrics$fixed.intercept, putative.nongrower.metrics$corr.free.intercept)), max(c(putative.nongrower.metrics$fixed.intercept, putative.nongrower.metrics$corr.free.intercept)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.intercept, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.intercept, pch=21, col="black", bg="green")

#*****Difference in slope (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.slope - putative.nongrower.metrics$fixed.slope), max(putative.nongrower.metrics$corr.free.slope - putative.nongrower.metrics$fixed.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in slope")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.slope - putative.nongrower.metrics$fixed.slope, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.intercept - putative.nongrower.metrics$fixed.intercept), max(putative.nongrower.metrics$corr.free.intercept - putative.nongrower.metrics$fixed.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.intercept - putative.nongrower.metrics$fixed.intercept, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - zero) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.intercept - 0), max(putative.nongrower.metrics$corr.free.intercept - 0))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.intercept - 0, pch=21, col="black", bg="skyblue")

#Slope vs intercept:
XLIM <- c(min(c(putative.nongrower.metrics$fixed.intercept, putative.nongrower.metrics$corr.free.intercept)), max(c(putative.nongrower.metrics$fixed.intercept, putative.nongrower.metrics$corr.free.intercept)))
YLIM <- c(min(c(putative.nongrower.metrics$fixed.slope, putative.nongrower.metrics$corr.free.slope)), max(c(putative.nongrower.metrics$fixed.slope, putative.nongrower.metrics$corr.free.slope)))
plot(x=0, y=1, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics$fixed.intercept, y=putative.nongrower.metrics$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics$corr.free.intercept, y=putative.nongrower.metrics$corr.free.slope, pch=21, col="black", bg="green")

#Slope vs intercept (zoomed in):
plot(x=0, y=1, pch=3, col="red", xlim=c(-0.02, 0.02), ylim=c(0.99, 1.01), xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics$fixed.intercept, y=putative.nongrower.metrics$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics$corr.free.intercept, y=putative.nongrower.metrics$corr.free.slope, pch=21, col="black", bg="green")

#Slope of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics$fixed.resid.slope), max(putative.nongrower.metrics$fixed.resid.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Slope of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs row'

#Intercept of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics$fixed.resid.intercept), max(putative.nongrower.metrics$fixed.resid.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Intercept of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$fixed.resid.intercept, pch=21, col="black", bg="white")
#exactly the same info as 'intercept vs row'

#Slope of residuals vs intercept of residuals:
XLIM <- c(min(putative.nongrower.metrics$fixed.resid.intercept), max(putative.nongrower.metrics$fixed.resid.intercept))
YLIM <- c(min(putative.nongrower.metrics$fixed.resid.slope), max(putative.nongrower.metrics$fixed.resid.slope))
plot(x=0, y=0, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept of residuals", ylab="Slope of residuals")
points(x=putative.nongrower.metrics$fixed.resid.intercept, y=putative.nongrower.metrics$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs intercept'

#Empirical SD vs mean (uncorrected x = unlabeled; uncorrected fixed y = labeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$fixed.mean.Y, putative.nongrower.metrics$corr.free.mean.Y)), max(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$fixed.mean.Y, putative.nongrower.metrics$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$fixed.sd.Y, putative.nongrower.metrics$corr.free.sd.Y)), max(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$fixed.sd.Y, putative.nongrower.metrics$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics$mean.X, y=putative.nongrower.metrics$sd.X, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics$fixed.mean.Y, y=putative.nongrower.metrics$fixed.sd.Y, pch=21, col="black", bg="yellow")
points(x=putative.nongrower.metrics$corr.free.mean.Y, y=putative.nongrower.metrics$corr.free.sd.Y, pch=21, col="black", bg="green")

#Empirical SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$corr.free.mean.Y)), max(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$corr.free.sd.Y)), max(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics$mean.X, y=putative.nongrower.metrics$sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics$mean.X[1:(dim(putative.nongrower.metrics)[1]-1)], y0=putative.nongrower.metrics$sd.X[1:(dim(putative.nongrower.metrics)[1]-1)], x1=putative.nongrower.metrics$mean.X[2:dim(putative.nongrower.metrics)[1]], y1=putative.nongrower.metrics$sd.X[2:dim(putative.nongrower.metrics)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics$corr.free.mean.Y, y=putative.nongrower.metrics$corr.free.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics$corr.free.mean.Y[1:(dim(putative.nongrower.metrics)[1]-1)], y0=putative.nongrower.metrics$corr.free.sd.Y[1:(dim(putative.nongrower.metrics)[1]-1)], x1=putative.nongrower.metrics$corr.free.mean.Y[2:dim(putative.nongrower.metrics)[1]], y1=putative.nongrower.metrics$corr.free.sd.Y[2:dim(putative.nongrower.metrics)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Empirical means vs row:
YLIM <- c(min(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$corr.free.mean.Y)), max(c(putative.nongrower.metrics$mean.X, putative.nongrower.metrics$corr.free.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Mean")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.mean.Y, pch=21, col="black", bg="green")
# mean.X is the same as corr.free.mean.Y if intercept correction is used

#Empirical SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$corr.free.sd.Y)), max(c(putative.nongrower.metrics$sd.X, putative.nongrower.metrics$corr.free.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="SD")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.sd.Y, pch=21, col="black", bg="green")

#Diff in empirical mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.mean.Y - putative.nongrower.metrics$mean.X), max(putative.nongrower.metrics$corr.free.mean.Y - putative.nongrower.metrics$mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in mean")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.mean.Y-putative.nongrower.metrics$mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in empirical means are essentially all zero if intercept correction is used

#*****Diff in empirical SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.sd.Y - putative.nongrower.metrics$sd.X), max(putative.nongrower.metrics$corr.free.sd.Y - putative.nongrower.metrics$sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in SD")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.sd.Y-putative.nongrower.metrics$sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics$norm.mean.X, putative.nongrower.metrics$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics$norm.mean.X, putative.nongrower.metrics$corr.free.norm.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics$norm.sd.X, putative.nongrower.metrics$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics$norm.sd.X, putative.nongrower.metrics$corr.free.norm.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics$norm.mean.X, y=putative.nongrower.metrics$norm.sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics$norm.mean.X[1:(dim(putative.nongrower.metrics)[1]-1)], y0=putative.nongrower.metrics$norm.sd.X[1:(dim(putative.nongrower.metrics)[1]-1)], x1=putative.nongrower.metrics$norm.mean.X[2:dim(putative.nongrower.metrics)[1]], y1=putative.nongrower.metrics$norm.sd.X[2:dim(putative.nongrower.metrics)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics$corr.free.norm.mean.Y, y=putative.nongrower.metrics$corr.free.norm.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics$corr.free.norm.mean.Y[1:(dim(putative.nongrower.metrics)[1]-1)], y0=putative.nongrower.metrics$corr.free.norm.sd.Y[1:(dim(putative.nongrower.metrics)[1]-1)], x1=putative.nongrower.metrics$corr.free.norm.mean.Y[2:dim(putative.nongrower.metrics)[1]], y1=putative.nongrower.metrics$corr.free.norm.sd.Y[2:dim(putative.nongrower.metrics)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Normal-fitted means vs row:
YLIM <- c(min(c(putative.nongrower.metrics$norm.mean.X, putative.nongrower.metrics$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics$norm.mean.X, putative.nongrower.metrics$corr.free.norm.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted mean")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$norm.mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.norm.mean.Y, pch=21, col="black", bg="green")
# norm.mean.X is the same as corr.free.norm.mean.Y if norm-fit correction is used

#Normal-fitted SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics$norm.sd.X, putative.nongrower.metrics$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics$norm.sd.X, putative.nongrower.metrics$corr.free.norm.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted SD")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$norm.sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.norm.sd.Y, pch=21, col="black", bg="green")

#***Diff in normal-fitted mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.norm.mean.Y - putative.nongrower.metrics$norm.mean.X), max(putative.nongrower.metrics$corr.free.norm.mean.Y - putative.nongrower.metrics$norm.mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted mean")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.norm.mean.Y-putative.nongrower.metrics$norm.mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in normal-fitted means are essentially all zero if normal-fit correction is used

#***Diff in normal-fitted SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics$corr.free.norm.sd.Y - putative.nongrower.metrics$norm.sd.X), max(putative.nongrower.metrics$corr.free.norm.sd.Y - putative.nongrower.metrics$norm.sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted SD")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.norm.sd.Y-putative.nongrower.metrics$norm.sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted NLL vs row:
YLIM <- c(min(c(putative.nongrower.metrics$norm.NLL.X, putative.nongrower.metrics$corr.free.norm.NLL.Y)), max(c(putative.nongrower.metrics$norm.NLL.X, putative.nongrower.metrics$corr.free.norm.NLL.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted NLL")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$norm.NLL.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=putative.nongrower.metrics$corr.free.norm.NLL.Y, pch=21, col="black", bg="green")

#Normal-fitted AICc (attempts to correct for sample size) vs row:
k <- 2
AICc.X <- (2*k) + (2*putative.nongrower.metrics$norm.NLL.X) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics$N-k-2))
AICc.Y <- (2*k) + (2*putative.nongrower.metrics$corr.free.norm.NLL.Y) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics$N-k-2))
YLIM <- c(min(c(AICc.X, AICc.Y)), max(c(AICc.X, AICc.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted AICc")
points(x=1:dim(putative.nongrower.metrics)[1], y=AICc.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics)[1], y=AICc.Y, pch=21, col="black", bg="green")




#Set a threshold percentile for identifying a set of potential non-growers according to a subset of selected metrics:
td.quantile.threshold <- 0.10

#Find the rows with the lowest absolute value of difference in slope (corrected-free - fixed):
td.abs.diff.slope.threshold <- quantile(x=abs(putative.nongrower.metrics$corr.free.slope - putative.nongrower.metrics$fixed.slope), probs=td.quantile.threshold)
row.set1 <- which(abs(putative.nongrower.metrics$corr.free.slope - putative.nongrower.metrics$fixed.slope) <= td.abs.diff.slope.threshold)

#Find the rows with the lowest absolute value of difference in normal-fitted SD (labeled - unlabeled):
td.abs.diff.norm.SD.threshold <- quantile(x=abs(putative.nongrower.metrics$corr.free.norm.sd.Y-putative.nongrower.metrics$norm.sd.X), probs=td.quantile.threshold)
row.set2 <- which(abs(putative.nongrower.metrics$corr.free.norm.sd.Y-putative.nongrower.metrics$norm.sd.X) <= td.abs.diff.norm.SD.threshold)

#Find the rows with the lowest absolute value of difference in empirical SD (labeled - unlabeled):
td.abs.diff.empir.SD.threshold <- quantile(x=abs(putative.nongrower.metrics$corr.free.sd.Y-putative.nongrower.metrics$sd.X), probs=td.quantile.threshold)
row.set3 <- which(abs(putative.nongrower.metrics$corr.free.sd.Y-putative.nongrower.metrics$sd.X) <= td.abs.diff.empir.SD.threshold)

#Find the rows with the lowest absolute value of difference in empirical mean (labeled - unlabeled):
td.abs.diff.empir.mean.threshold <- quantile(x=abs(putative.nongrower.metrics$corr.free.mean.Y-putative.nongrower.metrics$mean.X), probs=td.quantile.threshold)
row.set4 <- which(abs(putative.nongrower.metrics$corr.free.mean.Y-putative.nongrower.metrics$mean.X) <= td.abs.diff.empir.mean.threshold)


freq.of.rows <- as.data.frame(table(c(row.set1, row.set2, row.set3, row.set4)))
names(freq.of.rows) <- c("row", "freq")
freq.of.rows$row <- as.numeric(as.character(freq.of.rows$row))
freq.of.rows$abs.diff.slope <- abs(putative.nongrower.metrics$corr.free.slope[freq.of.rows$row] - putative.nongrower.metrics$fixed.slope[freq.of.rows$row])
freq.of.rows$abs.diff.norm.SD <- abs(putative.nongrower.metrics$corr.free.norm.sd.Y[freq.of.rows$row]-putative.nongrower.metrics$norm.sd.X[freq.of.rows$row])
freq.of.rows$abs.diff.empir.SD <- abs(putative.nongrower.metrics$corr.free.sd.Y[freq.of.rows$row]-putative.nongrower.metrics$sd.X[freq.of.rows$row])
freq.of.rows$abs.diff.empir.mean <- abs(putative.nongrower.metrics$corr.free.mean.Y[freq.of.rows$row]-putative.nongrower.metrics$mean.X[freq.of.rows$row])
freq.of.rows$norm.correction <- putative.nongrower.metrics$fixed.norm.mean.Y[freq.of.rows$row] - putative.nongrower.metrics$norm.mean.X[freq.of.rows$row]
freq.of.rows

freq.of.rows$row[freq.of.rows$freq == max(freq.of.rows$freq)]
freq.of.rows$row[freq.of.rows$abs.diff.slope == min(freq.of.rows$abs.diff.slope)]
freq.of.rows$row[freq.of.rows$abs.diff.norm.SD == min(freq.of.rows$abs.diff.norm.SD)]
freq.of.rows$row[freq.of.rows$abs.diff.empir.SD == min(freq.of.rows$abs.diff.empir.SD)]
freq.of.rows$row[freq.of.rows$abs.diff.empir.mean == min(freq.of.rows$abs.diff.empir.mean)]

plot(x=freq.of.rows$row, y=freq.of.rows$norm.correction)
#if get >1 row, then go for lowest abs.diff.norm.SD, then lowest abs.diff.slope in case of ties?
#Or, jsut go for lowest abs.diff.norm.SD, then lowest abs.diff.slope in case of ties right off the bat?




###### Compare replicate #1 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:
###### Start with only the set of taxa having the lowest delta-WAD; iteratively add taxa with the next-smallest absolute value residual:


#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in unlabeled WAD:
unlab.SD.percentile <- 0.5

#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in labeled WAD:
lab.SD.percentile <- 0.5

#Set the minimum number of taxa to start with:
min.num.nongrowers <- 10

#Calculate the mean and SD of WAD for each taxon across all unlabeled tubes:
curr.data.corr$unlab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, mean)
curr.data.corr$unlab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, sd)

#Calculate the mean and SD of WAD for each taxon across all labeled (18O) tubes:
curr.data.corr$lab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, mean)
curr.data.corr$lab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, sd)

#Apply the specified unlabeled percentile to set the threshold SD:
unlab.SD.threshold <- quantile(curr.data.corr$unlab.SD, unlab.SD.percentile)

#Exclude all taxa that have SD for WADs across all unlabeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.corr[curr.data.corr$unlab.SD <= unlab.SD.threshold,]

#Apply the specified labeled percentile to set the threshold SD:
lab.SD.threshold <- quantile(curr.data.corr$lab.SD, lab.SD.percentile)

#Exclude all taxa that have SD for WADs across all labeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.lowSD[curr.data.lowSD$lab.SD <= lab.SD.threshold,]


graphics.off()

#Create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa:
#And simultaneously create two more data frames: one that lists the taxa included and one the taxa excluded for each iteration
#Note: the three 'fit.norm.func' function calls slow this down a lot (i.e., from <1min to ~10min with ~60 taxa)
putative.nongrower.metrics2 <- data.frame(matrix(NA, 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers, 29))
names(putative.nongrower.metrics2) <- c("next.taxon.added", "N", "mean.X", "sd.X", "norm.mean.X", "norm.sd.X", "norm.NLL.X", "fixed.intercept", "fixed.slope", "fixed.correl", "fixed.r2", "fixed.r2.adj", "fixed.resid.intercept", "fixed.resid.slope", "fixed.mean.Y", "fixed.sd.Y", "fixed.norm.mean.Y", "fixed.norm.sd.Y", "fixed.norm.NLL.Y", "corr.free.intercept", "corr.free.slope", "corr.free.correl", "corr.free.r2", "corr.free.r2.adj", "corr.free.mean.Y", "corr.free.sd.Y", "corr.free.norm.mean.Y", "corr.free.norm.sd.Y", "corr.free.norm.NLL.Y")
taxa.in2 <- taxa.out2 <- data.frame(matrix(NA, dim(curr.data.lowSD)[1], 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers))
X.all <- curr.data.lowSD$unlab.mean
Y.all <- curr.data.lowSD$R1.18O.GL
TAX.all <- curr.data.lowSD$taxon
delta.WAD <- Y.all - X.all
X <- X.all[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]
Y <- Y.all[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]
TAX <- curr.data.lowSD$taxon[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]
mod3 <- lm(I(Y-1*X)~1)         #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
for (j in 0:(dim(curr.data.lowSD)[1] - min.num.nongrowers)){
  if (j == 0){
    nxt.index.to.add <- 0
    indices.to.keep <- which(Y.all %in% Y)
    putative.nongrower.metrics2$next.taxon.added[j+1] <- names(taxa.out2)[j+1] <- names(taxa.in2)[j+1] <- "none"
    X <- X.all[indices.to.keep]
    Y <- Y.all[indices.to.keep]
    TAX <- TAX.all[indices.to.keep]
    taxa.in2[1:length(TAX),j+1] <- as.character(TAX)
    taxa.out2[1:(dim(taxa.out2)[1]-min.num.nongrowers-j),j+1] <- as.character(TAX.all[which(!(Y.all %in% Y))])
    taxa.in2[,j+1] <- factor(as.character(taxa.in2[,j+1]))
    taxa.out2[,j+1] <- factor(as.character(taxa.out2[,j+1]))
  } else if (j != 0){
    Y.hats.all <- X.all + as.numeric(coef(mod3))
    Y.resids.all <- Y.all - Y.hats.all
    nxt.index.to.add <- which(abs(Y.resids.all) == min(abs(Y.resids.all[!(Y.all %in% Y)])))   #get the index of the taxon having an absolute value residual that matches the smallest absolute value residual of the taxa not already in the included taxa
    indices.to.keep <- sort(c(which(Y.all %in% Y), nxt.index.to.add))
    putative.nongrower.metrics2$next.taxon.added[j+1] <- as.character(TAX.all[nxt.index.to.add])
    names(taxa.out2)[j+1] <- names(taxa.in2)[j+1] <- paste("taxon.", as.character(TAX.all[nxt.index.to.add]), sep="")
    X <- X.all[indices.to.keep]
    Y <- Y.all[indices.to.keep]
    TAX <- TAX.all[indices.to.keep]
    taxa.in2[1:length(TAX),j+1] <- as.character(TAX)
    if (length(TAX.all[which(!(Y.all %in% Y))]) != 0){   #if there are still taxa left out, write them; if there are no taxa still left out, don't write anything (leave the column full of NAs)
      taxa.out2[1:(dim(taxa.out2)[1]-min.num.nongrowers-j),j+1] <- as.character(TAX.all[which(!(Y.all %in% Y))])
    }
    taxa.in2[,j+1] <- factor(as.character(taxa.in2[,j+1]))
    taxa.out2[,j+1] <- factor(as.character(taxa.out2[,j+1]))
  }
  #(algorithm differs from previous above this point -- apart from putative.nongrower.metrics vs putative.nongrower.metrics2 & taxa.in vs taxa.in2 & taxa.out vs taxa.out2 & mod1 vs mod3 & mod2 vs mod4)
  norm.fit.X <- fit.norm.func(x=sort(X), z=(1:length(X))/length(X), CI=0.90)                         #fit normal cdf
  norm.fit.Y <- fit.norm.func(x=sort(Y), z=(1:length(Y))/length(Y), CI=0.90)                         #fit normal cdf
  mod3 <- lm(I(Y-1*X)~1)                                                                             #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  Y.corr <- Y - (norm.fit.Y$mean - norm.fit.X$mean)                                                  #correct the labeled WADs using the difference in normal-fitted means of putative nongrowing taxa in labeled tubes and unlabeled tubes
  # Y.corr <- Y - as.numeric(coef(mod3))                                                               #correct the labeled WADS using the intercept term from the regression with fixed slope of 1
  norm.fit.Y.corr <- fit.norm.func(x=sort(Y.corr), z=(1:length(Y.corr))/length(Y.corr), CI=0.90)     #fit normal cdf
  mod3.resid <- lm(as.numeric(resid(mod3))~X)                                                        #regression of residuals on x-values
  mod4 <- lm(Y.corr~X)                                                                               #free intercept and slope of 'corrected' data
  putative.nongrower.metrics2$N[j+1] <- length(Y)
  putative.nongrower.metrics2$mean.X[j+1] <- mean(X)                                                 #empirical mean
  putative.nongrower.metrics2$sd.X[j+1] <- sd(X)                                                     #empirical sd
  putative.nongrower.metrics2$norm.mean.X[j+1] <- norm.fit.X$mean                                    #fitted normal distribution mean
  putative.nongrower.metrics2$norm.sd.X[j+1] <- norm.fit.X$stdev                                     #fitted normal distribution sd
  putative.nongrower.metrics2$norm.NLL.X[j+1] <- norm.fit.X$NLL                                      #NLL of fitted normal distribution
  putative.nongrower.metrics2$fixed.intercept[j+1] <- as.numeric(coef(mod3))
  putative.nongrower.metrics2$fixed.slope[j+1] <- 1
  putative.nongrower.metrics2$fixed.correl[j+1] <- cor(X, Y)
  Y.hats <- X+as.numeric(coef(mod3))
  fixed.r2 <- 1-(sum((Y-Y.hats)^2)/sum((Y-mean(Y))^2))
  putative.nongrower.metrics2$fixed.r2[j+1] <- fixed.r2
  putative.nongrower.metrics2$fixed.r2.adj[j+1] <- 1-(((1-fixed.r2)*(length(Y)-1))/(length(Y)-length(coef(mod3))-1))
  putative.nongrower.metrics2$fixed.resid.intercept[j+1] <- as.numeric(coef(mod3.resid)[1])          #intercept of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics2$fixed.resid.slope[j+1] <-  as.numeric(coef(mod3.resid)[2])             #slope of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics2$fixed.mean.Y[j+1] <- mean(Y)                                           #empirical mean
  putative.nongrower.metrics2$fixed.sd.Y[j+1] <- sd(Y)                                               #empirical sd
  putative.nongrower.metrics2$fixed.norm.mean.Y[j+1] <- norm.fit.Y$mean                              #fitted normal distribution mean
  putative.nongrower.metrics2$fixed.norm.sd.Y[j+1] <- norm.fit.Y$stdev                               #fitted normal distribution sd
  putative.nongrower.metrics2$fixed.norm.NLL.Y[j+1] <- norm.fit.Y$NLL                                #NLL of fitted normal distribution
  putative.nongrower.metrics2$corr.free.intercept[j+1] <- as.numeric(coef(mod4))[1]
  putative.nongrower.metrics2$corr.free.slope[j+1] <- as.numeric(coef(mod4))[2]
  putative.nongrower.metrics2$corr.free.correl[j+1] <- cor(X, Y.corr)
  putative.nongrower.metrics2$corr.free.r2[j+1] <- summary(mod4)$r.squared
  putative.nongrower.metrics2$corr.free.r2.adj[j+1] <- summary(mod4)$adj.r.squared
  putative.nongrower.metrics2$corr.free.mean.Y[j+1] <- mean(Y.corr)                                  #empirical mean
  putative.nongrower.metrics2$corr.free.sd.Y[j+1] <- sd(Y.corr)                                      #empirical sd
  putative.nongrower.metrics2$corr.free.norm.mean.Y[j+1] <- norm.fit.Y.corr$mean                     #fitted normal distribution mean
  putative.nongrower.metrics2$corr.free.norm.sd.Y[j+1] <- norm.fit.Y.corr$stdev                      #fitted normal distribution sd
  putative.nongrower.metrics2$corr.free.norm.NLL.Y[j+1] <- norm.fit.Y.corr$NLL                       #NLL of fitted normal distribution
}


#Write the output tables to text files:
  write.table(putative.nongrower.metrics2, "qSIP_output/RM_DIM_putative_nongrower_metrics_test2.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.in2, "qSIP_output/RM_DIM_taxa_in_test2.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.out2, "qSIP_output/RM_DIM_taxa_out_test2.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Plots of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the next-smallest absolute value residual is added at a time:
#Black line = regression line with a fixed slope of 1 and a fitted intercept term
#Blue line = 1:1 line (the expected relationship after correcting for the offset - i.e., the intercept term in the fixed slope=1 regression above - assuming all growers have been removed from the dataset)
#Red dotted line = regression line (with fitted intercept and slope terms) of the offset-corrected data
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot_bottom_up.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics2)[1]){
  X.plot <- curr.data.lowSD$unlab.mean[curr.data.lowSD$taxon %in% c(as.character(curr.data.lowSD$taxon[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]), putative.nongrower.metrics2$next.taxon.added[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[curr.data.lowSD$taxon %in% c(as.character(curr.data.lowSD$taxon[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]), putative.nongrower.metrics2$next.taxon.added[1:j])]
  XLIM <- YLIM <- c(min(curr.data.lowSD$unlab.mean, curr.data.lowSD$R1.18O.GL), max(curr.data.lowSD$unlab.mean, curr.data.lowSD$R1.18O.GL))
  plot(x=X.plot, y=Y.plot, xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics2$next.taxon.added[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(a=0, b=1, col="blue", lwd=2)
  abline(a=putative.nongrower.metrics2$fixed.intercept[j], b=putative.nongrower.metrics2$fixed.slope[j], col="black", lwd=2)
  abline(a=putative.nongrower.metrics2$corr.free.intercept[j], b=putative.nongrower.metrics2$corr.free.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Plots of residuals of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the highest positive residual is removed at a time:
#Black line = predicted mean line (residual=0)
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot_resid_bottom_up.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				     #set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics2)[1]){
  X.all <- curr.data.lowSD$unlab.mean
  Y.all <- curr.data.lowSD$R1.18O.GL
  X.plot <- curr.data.lowSD$unlab.mean[curr.data.lowSD$taxon %in% c(as.character(curr.data.lowSD$taxon[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]), putative.nongrower.metrics2$next.taxon.added[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[curr.data.lowSD$taxon %in% c(as.character(curr.data.lowSD$taxon[delta.WAD %in% sort(delta.WAD)[1:min.num.nongrowers]]), putative.nongrower.metrics2$next.taxon.added[1:j])]
  mod.all.temp <- lm(I(Y.all-1*X.all)~1)                       #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  mod.temp <- lm(I(Y.plot-1*X.plot)~1)                       #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  resid.mod.temp <- lm(as.numeric(resid(mod.temp))~X.plot)   #regression of residuals on x-values (unabeled mean WAD)
  XLIM <- c(min(X.all), max(X.all))    
  YLIM <- c(min(as.numeric(resid(mod.all.temp))), max(as.numeric(resid(mod.all.temp))))
  plot(x=X.plot, y=as.numeric(resid(mod.temp)), xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Resifual of labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics2$next.taxon.added[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(h=0, col="black", lwd=2)
  abline(a=putative.nongrower.metrics2$fixed.resid.intercept[j], b=putative.nongrower.metrics2$fixed.resid.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)




#Assessing the fit of this algorithm (above) for identifying non-growers:


head(putative.nongrower.metrics2)

#N vs row:
plot(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$N, xlab="Row", ylab="N")

#Compare the two ways to correct WADS in labeled tubes:
#Note that (putative.nongrower.metrics$fixed.mean.Y - putative.nongrower.metrics$mean.X) ...is equal to... putative.nongrower.metrics$fixed.intercept
intercept.correction <- putative.nongrower.metrics2$fixed.intercept
norm.correction <- (putative.nongrower.metrics2$fixed.norm.mean.Y - putative.nongrower.metrics2$norm.mean.X)
XLIM <- YLIM <- c(min(c(intercept.correction, norm.correction)), max(c(intercept.correction, norm.correction)))
plot(x=intercept.correction, y=norm.correction, xlim=XLIM, ylim=YLIM)
arrows(x0=intercept.correction[1:(length(intercept.correction)-1)], y0=norm.correction[1:(length(norm.correction)-1)], x1=intercept.correction[2:length(intercept.correction)], y1=norm.correction[2:length(norm.correction)], lwd=1, length=0.025, angle=30, code=2, col="blue")
abline(a=0, b=1)

#Correlation vs row:
plot(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.correl, xlab="Row", ylab="Correlation coefficient")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.correl, pch=21, col="black", bg="green")
# fixed.correl is the same as corr.free.correl

#R2 vs row:
plot(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.r2, xlab="Row", ylab="R2")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.r2, pch=21, col="black", bg="green")

#Adjusted R2 vs row:
plot(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.r2.adj, xlab="Row", ylab="Adjusted R2")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.r2.adj, pch=21, col="black", bg="green")

#Slope vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$fixed.slope, putative.nongrower.metrics2$corr.free.slope)), max(c(putative.nongrower.metrics2$fixed.slope, putative.nongrower.metrics2$corr.free.slope)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Slope")
abline(h=1)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.slope, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.slope, pch=21, col="black", bg="green")

#***Intercept vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$fixed.intercept, putative.nongrower.metrics2$corr.free.intercept)), max(c(putative.nongrower.metrics2$fixed.intercept, putative.nongrower.metrics2$corr.free.intercept)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.intercept, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.intercept, pch=21, col="black", bg="green")

#*****Difference in slope (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.slope - putative.nongrower.metrics2$fixed.slope), max(putative.nongrower.metrics2$corr.free.slope - putative.nongrower.metrics2$fixed.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in slope")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.slope - putative.nongrower.metrics2$fixed.slope, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.intercept - putative.nongrower.metrics2$fixed.intercept), max(putative.nongrower.metrics2$corr.free.intercept - putative.nongrower.metrics2$fixed.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.intercept - putative.nongrower.metrics2$fixed.intercept, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - zero) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.intercept - 0), max(putative.nongrower.metrics2$corr.free.intercept - 0))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.intercept - 0, pch=21, col="black", bg="skyblue")

#Slope vs intercept:
XLIM <- c(min(c(putative.nongrower.metrics2$fixed.intercept, putative.nongrower.metrics2$corr.free.intercept)), max(c(putative.nongrower.metrics2$fixed.intercept, putative.nongrower.metrics2$corr.free.intercept)))
YLIM <- c(min(c(putative.nongrower.metrics2$fixed.slope, putative.nongrower.metrics2$corr.free.slope)), max(c(putative.nongrower.metrics2$fixed.slope, putative.nongrower.metrics2$corr.free.slope)))
plot(x=0, y=1, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics2$fixed.intercept, y=putative.nongrower.metrics2$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics2$corr.free.intercept, y=putative.nongrower.metrics2$corr.free.slope, pch=21, col="black", bg="green")

#Slope vs intercept (zoomed in):
plot(x=0, y=1, pch=3, col="red", xlim=c(-0.02, 0.02), ylim=c(0.99, 1.01), xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics2$fixed.intercept, y=putative.nongrower.metrics2$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics2$corr.free.intercept, y=putative.nongrower.metrics2$corr.free.slope, pch=21, col="black", bg="green")

#Slope of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics2$fixed.resid.slope), max(putative.nongrower.metrics2$fixed.resid.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Slope of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs row'

#Intercept of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics2$fixed.resid.intercept), max(putative.nongrower.metrics2$fixed.resid.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Intercept of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$fixed.resid.intercept, pch=21, col="black", bg="white")
#exactly the same info as 'intercept vs row'

#Slope of residuals vs intercept of residuals:
XLIM <- c(min(putative.nongrower.metrics2$fixed.resid.intercept), max(putative.nongrower.metrics2$fixed.resid.intercept))
YLIM <- c(min(putative.nongrower.metrics2$fixed.resid.slope), max(putative.nongrower.metrics2$fixed.resid.slope))
plot(x=0, y=0, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept of residuals", ylab="Slope of residuals")
points(x=putative.nongrower.metrics2$fixed.resid.intercept, y=putative.nongrower.metrics2$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs intercept'

#Empirical SD vs mean (uncorrected x = unlabeled; uncorrected fixed y = labeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$fixed.mean.Y, putative.nongrower.metrics2$corr.free.mean.Y)), max(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$fixed.mean.Y, putative.nongrower.metrics2$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$fixed.sd.Y, putative.nongrower.metrics2$corr.free.sd.Y)), max(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$fixed.sd.Y, putative.nongrower.metrics2$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics2$mean.X, y=putative.nongrower.metrics2$sd.X, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics2$fixed.mean.Y, y=putative.nongrower.metrics2$fixed.sd.Y, pch=21, col="black", bg="yellow")
points(x=putative.nongrower.metrics2$corr.free.mean.Y, y=putative.nongrower.metrics2$corr.free.sd.Y, pch=21, col="black", bg="green")

#Empirical SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$corr.free.mean.Y)), max(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$corr.free.sd.Y)), max(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics2$mean.X, y=putative.nongrower.metrics2$sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics2$mean.X[1:(dim(putative.nongrower.metrics2)[1]-1)], y0=putative.nongrower.metrics2$sd.X[1:(dim(putative.nongrower.metrics2)[1]-1)], x1=putative.nongrower.metrics2$mean.X[2:dim(putative.nongrower.metrics2)[1]], y1=putative.nongrower.metrics2$sd.X[2:dim(putative.nongrower.metrics2)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics2$corr.free.mean.Y, y=putative.nongrower.metrics2$corr.free.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics2$corr.free.mean.Y[1:(dim(putative.nongrower.metrics2)[1]-1)], y0=putative.nongrower.metrics2$corr.free.sd.Y[1:(dim(putative.nongrower.metrics2)[1]-1)], x1=putative.nongrower.metrics2$corr.free.mean.Y[2:dim(putative.nongrower.metrics2)[1]], y1=putative.nongrower.metrics2$corr.free.sd.Y[2:dim(putative.nongrower.metrics2)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Empirical means vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$corr.free.mean.Y)), max(c(putative.nongrower.metrics2$mean.X, putative.nongrower.metrics2$corr.free.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Mean")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.mean.Y, pch=21, col="black", bg="green")
# mean.X is the same as corr.free.mean.Y if intercept correction is used

#Empirical SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$corr.free.sd.Y)), max(c(putative.nongrower.metrics2$sd.X, putative.nongrower.metrics2$corr.free.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="SD")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.sd.Y, pch=21, col="black", bg="green")

#Diff in empirical mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.mean.Y - putative.nongrower.metrics2$mean.X), max(putative.nongrower.metrics2$corr.free.mean.Y - putative.nongrower.metrics2$mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in mean")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.mean.Y-putative.nongrower.metrics2$mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in empirical means are essentially all zero if intercept correction is used

#*****Diff in empirical SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.sd.Y - putative.nongrower.metrics2$sd.X), max(putative.nongrower.metrics2$corr.free.sd.Y - putative.nongrower.metrics2$sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in SD")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.sd.Y-putative.nongrower.metrics2$sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics2$norm.mean.X, putative.nongrower.metrics2$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics2$norm.mean.X, putative.nongrower.metrics2$corr.free.norm.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics2$norm.sd.X, putative.nongrower.metrics2$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics2$norm.sd.X, putative.nongrower.metrics2$corr.free.norm.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics2$norm.mean.X, y=putative.nongrower.metrics2$norm.sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics2$norm.mean.X[1:(dim(putative.nongrower.metrics2)[1]-1)], y0=putative.nongrower.metrics2$norm.sd.X[1:(dim(putative.nongrower.metrics2)[1]-1)], x1=putative.nongrower.metrics2$norm.mean.X[2:dim(putative.nongrower.metrics2)[1]], y1=putative.nongrower.metrics2$norm.sd.X[2:dim(putative.nongrower.metrics2)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics2$corr.free.norm.mean.Y, y=putative.nongrower.metrics2$corr.free.norm.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics2$corr.free.norm.mean.Y[1:(dim(putative.nongrower.metrics2)[1]-1)], y0=putative.nongrower.metrics2$corr.free.norm.sd.Y[1:(dim(putative.nongrower.metrics2)[1]-1)], x1=putative.nongrower.metrics2$corr.free.norm.mean.Y[2:dim(putative.nongrower.metrics2)[1]], y1=putative.nongrower.metrics2$corr.free.norm.sd.Y[2:dim(putative.nongrower.metrics2)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Normal-fitted means vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$norm.mean.X, putative.nongrower.metrics2$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics2$norm.mean.X, putative.nongrower.metrics2$corr.free.norm.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted mean")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$norm.mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.norm.mean.Y, pch=21, col="black", bg="green")
# norm.mean.X is the same as corr.free.norm.mean.Y if norm-fit correction is used

#Normal-fitted SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$norm.sd.X, putative.nongrower.metrics2$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics2$norm.sd.X, putative.nongrower.metrics2$corr.free.norm.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted SD")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$norm.sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.norm.sd.Y, pch=21, col="black", bg="green")

#***Diff in normal-fitted mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.norm.mean.Y - putative.nongrower.metrics2$norm.mean.X), max(putative.nongrower.metrics2$corr.free.norm.mean.Y - putative.nongrower.metrics2$norm.mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted mean")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.norm.mean.Y-putative.nongrower.metrics2$norm.mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in normal-fitted means are essentially all zero if normal-fit correction is used

#***Diff in normal-fitted SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics2$corr.free.norm.sd.Y - putative.nongrower.metrics2$norm.sd.X), max(putative.nongrower.metrics2$corr.free.norm.sd.Y - putative.nongrower.metrics2$norm.sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted SD")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.norm.sd.Y-putative.nongrower.metrics2$norm.sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted NLL vs row:
YLIM <- c(min(c(putative.nongrower.metrics2$norm.NLL.X, putative.nongrower.metrics2$corr.free.norm.NLL.Y)), max(c(putative.nongrower.metrics2$norm.NLL.X, putative.nongrower.metrics2$corr.free.norm.NLL.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted NLL")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$norm.NLL.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=putative.nongrower.metrics2$corr.free.norm.NLL.Y, pch=21, col="black", bg="green")

#Normal-fitted AICc (attempts to correct for sample size) vs row:
k <- 2
AICc.X <- (2*k) + (2*putative.nongrower.metrics2$norm.NLL.X) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics2$N-k-2))
AICc.Y <- (2*k) + (2*putative.nongrower.metrics2$corr.free.norm.NLL.Y) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics2$N-k-2))
YLIM <- c(min(c(AICc.X, AICc.Y)), max(c(AICc.X, AICc.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics2)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted AICc")
points(x=1:dim(putative.nongrower.metrics2)[1], y=AICc.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics2)[1], y=AICc.Y, pch=21, col="black", bg="green")




###### Compare replicate #1 of the 18O Grassland treatment to the mean of all (9) unlabeled replicates:
###### Start with all data; iteratively remove the data point with the largest absolute value residual:


#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in unlabeled WAD:
unlab.SD.percentile <- 0.5

#Set a percentile for determining the threshold SD for excluding taxa with relatively high variability in labeled WAD:
lab.SD.percentile <- 0.5

#Set the minimum number of taxa that can remain after excluding putative growers:
min.num.nongrowers <- 10

#Calculate the mean and SD of WAD for each taxon across all unlabeled tubes:
curr.data.corr$unlab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, mean)
curr.data.corr$unlab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% unlab.corr.names], 1, sd)

#Calculate the mean and SD of WAD for each taxon across all labeled (18O) tubes:
curr.data.corr$lab.mean <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, mean)
curr.data.corr$lab.SD <- apply(curr.data.corr[, names(curr.data.corr) %in% lab.names], 1, sd)

#Apply the specified unlabeled percentile to set the threshold SD:
unlab.SD.threshold <- quantile(curr.data.corr$unlab.SD, unlab.SD.percentile)

#Exclude all taxa that have SD for WADs across all unlabeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.corr[curr.data.corr$unlab.SD <= unlab.SD.threshold,]

#Apply the specified labeled percentile to set the threshold SD:
lab.SD.threshold <- quantile(curr.data.corr$lab.SD, lab.SD.percentile)

#Exclude all taxa that have SD for WADs across all labeled tubes that exceeds the threshold SD (i.e., keep only taxa with relatively low variability in WAD):
curr.data.lowSD <- curr.data.lowSD[curr.data.lowSD$lab.SD <= lab.SD.threshold,]


graphics.off()

#Create a data frame of metrics associated with different subsets of putative nongrowing taxa in the labeled treatment for use in assessing a 'match' with unlabeled taxa:
#And simultaneously create two more data frames: one that lists the taxa included and one the taxa excluded for each iteration
#Note: the three 'fit.norm.func' function calls slow this down a lot (i.e., from <1min to ~10min with ~60 taxa)
putative.nongrower.metrics3 <- data.frame(matrix(NA, 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers, 29))
names(putative.nongrower.metrics3) <- c("next.taxon.dropped", "N", "mean.X", "sd.X", "norm.mean.X", "norm.sd.X", "norm.NLL.X", "fixed.intercept", "fixed.slope", "fixed.correl", "fixed.r2", "fixed.r2.adj", "fixed.resid.intercept", "fixed.resid.slope", "fixed.mean.Y", "fixed.sd.Y", "fixed.norm.mean.Y", "fixed.norm.sd.Y", "fixed.norm.NLL.Y", "corr.free.intercept", "corr.free.slope", "corr.free.correl", "corr.free.r2", "corr.free.r2.adj", "corr.free.mean.Y", "corr.free.sd.Y", "corr.free.norm.mean.Y", "corr.free.norm.sd.Y", "corr.free.norm.NLL.Y")
taxa.in3 <- taxa.out3 <- data.frame(matrix(NA, dim(curr.data.lowSD)[1], 1 + dim(curr.data.lowSD)[1] - min.num.nongrowers))
X <- curr.data.lowSD$unlab.mean
Y <- curr.data.lowSD$R1.18O.GL
TAX <- curr.data.lowSD$taxon
mod1 <- lm(I(Y-1*X)~1)         #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
for (j in 0:(dim(curr.data.lowSD)[1] - min.num.nongrowers)){
  if (j == 0){
    nxt.index.to.drop <- 0
    indices.to.keep <- 1:length(Y)
    putative.nongrower.metrics3$next.taxon.dropped[j+1] <- names(taxa.out3)[j+1] <- names(taxa.in3)[j+1] <- "none"
    taxa.out3[j+1,(j+1):dim(taxa.out3)[2]] <- rep(NA, dim(taxa.out3)[2]-j)
    X <- X[indices.to.keep]
    Y <- Y[indices.to.keep]
    TAX <- TAX[indices.to.keep]
    taxa.in3[1:length(TAX),j+1] <- as.character(TAX)
    taxa.in3[,j+1] <- factor(as.character(taxa.in3[,j+1]))
    taxa.out3[,j+1] <- factor(as.character(taxa.out3[,j+1]))
  } else if (j != 0){
    nxt.index.to.drop <- which(abs(as.numeric(resid(mod1))) == max(abs(as.numeric(resid(mod1)))))
    indices.to.keep <- which(abs(as.numeric(resid(mod1))) < max(abs(as.numeric(resid(mod1)))))
    putative.nongrower.metrics3$next.taxon.dropped[j+1] <- as.character(TAX[nxt.index.to.drop])
    names(taxa.out3)[j+1] <- names(taxa.in3)[j+1] <- paste("taxon.", as.character(TAX[nxt.index.to.drop]), sep="")
    taxa.out3[j+1,(j+1):dim(taxa.out3)[2]] <- rep(as.character(TAX[nxt.index.to.drop]), dim(taxa.out3)[2]-j)
    X <- X[indices.to.keep]
    Y <- Y[indices.to.keep]
    TAX <- TAX[indices.to.keep]
    taxa.in3[1:length(TAX),j+1] <- as.character(TAX)
    taxa.in3[,j+1] <- factor(as.character(taxa.in3[,j+1]))
    taxa.out3[,j+1] <- factor(as.character(taxa.out3[,j+1]))
  }
  norm.fit.X <- fit.norm.func(x=sort(X), z=(1:length(X))/length(X), CI=0.90)                         #fit normal cdf
  norm.fit.Y <- fit.norm.func(x=sort(Y), z=(1:length(Y))/length(Y), CI=0.90)                         #fit normal cdf
  mod1 <- lm(I(Y-1*X)~1)                                                                             #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  Y.corr <- Y - (norm.fit.Y$mean - norm.fit.X$mean)                                                  #correct the labeled WADs using the difference in normal-fitted means of putative nongrowing taxa in labeled tubes and unlabeled tubes
  # Y.corr <- Y - as.numeric(coef(mod1))                                                               #correct the labeled WADs using the intercept term from the regression with fixed slope of 1
  norm.fit.Y.corr <- fit.norm.func(x=sort(Y.corr), z=(1:length(Y.corr))/length(Y.corr), CI=0.90)     #fit normal cdf
  mod1.resid <- lm(as.numeric(resid(mod1))~X)                                                        #regression of residuals on x-values
  mod2 <- lm(Y.corr~X)                                                                               #free intercept and slope of 'corrected' data
  putative.nongrower.metrics3$N[j+1] <- length(Y)
  putative.nongrower.metrics3$mean.X[j+1] <- mean(X)                                                 #empirical mean
  putative.nongrower.metrics3$sd.X[j+1] <- sd(X)                                                     #empirical sd
  putative.nongrower.metrics3$norm.mean.X[j+1] <- norm.fit.X$mean                                    #fitted normal distribution mean
  putative.nongrower.metrics3$norm.sd.X[j+1] <- norm.fit.X$stdev                                     #fitted normal distribution sd
  putative.nongrower.metrics3$norm.NLL.X[j+1] <- norm.fit.X$NLL                                      #NLL of fitted normal distribution
  putative.nongrower.metrics3$fixed.intercept[j+1] <- as.numeric(coef(mod1))
  putative.nongrower.metrics3$fixed.slope[j+1] <- 1
  putative.nongrower.metrics3$fixed.correl[j+1] <- cor(X, Y)
  Y.hats <- X+as.numeric(coef(mod1))
  fixed.r2 <- 1-(sum((Y-Y.hats)^2)/sum((Y-mean(Y))^2))
  putative.nongrower.metrics3$fixed.r2[j+1] <- fixed.r2
  putative.nongrower.metrics3$fixed.r2.adj[j+1] <- 1-(((1-fixed.r2)*(length(Y)-1))/(length(Y)-length(coef(mod1))-1))
  putative.nongrower.metrics3$fixed.resid.intercept[j+1] <- as.numeric(coef(mod1.resid)[1])          #intercept of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics3$fixed.resid.slope[j+1] <-  as.numeric(coef(mod1.resid)[2])             #slope of residuals vs x-values of the regression with a fixed slope of 1
  putative.nongrower.metrics3$fixed.mean.Y[j+1] <- mean(Y)                                           #empirical mean
  putative.nongrower.metrics3$fixed.sd.Y[j+1] <- sd(Y)                                               #empirical sd
  putative.nongrower.metrics3$fixed.norm.mean.Y[j+1] <- norm.fit.Y$mean                              #fitted normal distribution mean
  putative.nongrower.metrics3$fixed.norm.sd.Y[j+1] <- norm.fit.Y$stdev                               #fitted normal distribution sd
  putative.nongrower.metrics3$fixed.norm.NLL.Y[j+1] <- norm.fit.Y$NLL                                #NLL of fitted normal distribution
  putative.nongrower.metrics3$corr.free.intercept[j+1] <- as.numeric(coef(mod2))[1]
  putative.nongrower.metrics3$corr.free.slope[j+1] <- as.numeric(coef(mod2))[2]
  putative.nongrower.metrics3$corr.free.correl[j+1] <- cor(X, Y.corr)
  putative.nongrower.metrics3$corr.free.r2[j+1] <- summary(mod2)$r.squared
  putative.nongrower.metrics3$corr.free.r2.adj[j+1] <- summary(mod2)$adj.r.squared
  putative.nongrower.metrics3$corr.free.mean.Y[j+1] <- mean(Y.corr)                                  #empirical mean
  putative.nongrower.metrics3$corr.free.sd.Y[j+1] <- sd(Y.corr)                                      #empirical sd
  putative.nongrower.metrics3$corr.free.norm.mean.Y[j+1] <- norm.fit.Y.corr$mean                     #fitted normal distribution mean
  putative.nongrower.metrics3$corr.free.norm.sd.Y[j+1] <- norm.fit.Y.corr$stdev                      #fitted normal distribution sd
  putative.nongrower.metrics3$corr.free.norm.NLL.Y[j+1] <- norm.fit.Y.corr$NLL                       #NLL of fitted normal distribution
}


#Write the output tables to text files:
  write.table(putative.nongrower.metrics3, "qSIP_output/RM_DIM_putative_nongrower_metrics_test3.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.in3, "qSIP_output/RM_DIM_taxa_in_test3.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)
  write.table(taxa.out3, "qSIP_output/RM_DIM_taxa_out_test3.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Plots of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the highest absolute value residual is removed at a time:
#Black line = regression line with a fixed slope of 1 and a fitted intercept term
#Blue line = 1:1 line (the expected relationship after correcting for the offset - i.e., the intercept term in the fixed slope=1 regression above - assuming all growers have been removed from the dataset)
#Red dotted line = regression line (with fitted intercept and slope terms) of the offset-corrected data
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot_top_down_alt.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics3)[1]){
  X.plot <- curr.data.lowSD$unlab.mean[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics3$next.taxon.dropped[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics3$next.taxon.dropped[1:j])]
  if (j == 1){
    XLIM <- YLIM <- c(min(c(X.plot, Y.plot)), max(c(X.plot, Y.plot)))
  }
  plot(x=X.plot, y=Y.plot, xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics3$next.taxon.dropped[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(a=0, b=1, col="blue", lwd=2)
  abline(a=putative.nongrower.metrics3$fixed.intercept[j], b=putative.nongrower.metrics3$fixed.slope[j], col="black", lwd=2)
  abline(a=putative.nongrower.metrics3$corr.free.intercept[j], b=putative.nongrower.metrics3$corr.free.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)


#Plots of residuals of labeled WAD from one tube vs. unlabeled mean WAD; from L to R and top to bottom: one taxon with the highest absolute value residual is removed at a time:
#Black line = predicted mean line (residual=0)
#####{
graphics.off()
# dev.new(width=24, height=18.5)
pdf(file="qSIP_output/Figures/RM_DIM_GL_putative_nongrower_testplot_resid_top_down_alt.pdf", width=24, height=18.5)
par(mfrow=c(10, 12))
par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				     #set the margins (bottom, left, top, right) in inches
for (j in 1:dim(putative.nongrower.metrics3)[1]){
  X.plot <- curr.data.lowSD$unlab.mean[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics3$next.taxon.dropped[1:j])]
  Y.plot <- curr.data.lowSD$R1.18O.GL[!(curr.data.lowSD$taxon %in% putative.nongrower.metrics3$next.taxon.dropped[1:j])]
  mod.temp <- lm(I(Y.plot-1*X.plot)~1)                       #fixed slope of 1; note that the function "I()" is used to inhibit the interpretation of operators such as "+", "-", "*" and "^" as formula operators, so they are instead used as arithmetical operators.
  resid.mod.temp <- lm(as.numeric(resid(mod.temp))~X.plot)   #regression of residuals on x-values (unabeled mean WAD)
  if (j == 1){
    XLIM <- c(min(X.plot), max(X.plot))    
    YLIM <- c(min(as.numeric(resid(mod.temp))), max(as.numeric(resid(mod.temp))))
  }
  plot(x=X.plot, y=as.numeric(resid(mod.temp)), xlim=XLIM, ylim=YLIM, cex=0.5, pch=21, col="black", bg="black", xlab="", ylab="", xaxt="n", yaxt="n")
  par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
  axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Unlabeled mean WAD", side=1, line=1.35, cex=0.75)
  par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
  axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
  mtext("Resifual of labeled WAD", side=2, line=2.4, cex=0.75)
  mtext(paste("row ", j, "; taxon ", putative.nongrower.metrics3$next.taxon.dropped[j], sep=""), side=3, line=0.1, cex=0.75)
  abline(h=0, col="black", lwd=2)
  abline(a=putative.nongrower.metrics3$fixed.resid.intercept[j], b=putative.nongrower.metrics3$fixed.resid.slope[j], col="red", lwd=2, lty=3)
}
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)




#Assessing the fit of this algorithm (above) for identifying non-growers:


head(putative.nongrower.metrics3)

#N vs row:
plot(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$N, xlab="Row", ylab="N")

#Compare the two ways to correct WADS in labeled tubes:
#Note that (putative.nongrower.metrics3$fixed.mean.Y - putative.nongrower.metrics3$mean.X) ...is equal to... putative.nongrower.metrics3$fixed.intercept
intercept.correction <- putative.nongrower.metrics3$fixed.intercept
norm.correction <- (putative.nongrower.metrics3$fixed.norm.mean.Y - putative.nongrower.metrics3$norm.mean.X)
XLIM <- YLIM <- c(min(c(intercept.correction, norm.correction)), max(c(intercept.correction, norm.correction)))
plot(x=intercept.correction, y=norm.correction, xlim=XLIM, ylim=YLIM)
arrows(x0=intercept.correction[1:(length(intercept.correction)-1)], y0=norm.correction[1:(length(norm.correction)-1)], x1=intercept.correction[2:length(intercept.correction)], y1=norm.correction[2:length(norm.correction)], lwd=1, length=0.025, angle=30, code=2, col="blue")
abline(a=0, b=1)

#Correlation vs row:
plot(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.correl, xlab="Row", ylab="Correlation coefficient")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.correl, pch=21, col="black", bg="green")
# fixed.correl is the same as corr.free.correl

#R2 vs row:
plot(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.r2, xlab="Row", ylab="R2")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.r2, pch=21, col="black", bg="green")

#Adjusted R2 vs row:
plot(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.r2.adj, xlab="Row", ylab="Adjusted R2")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.r2.adj, pch=21, col="black", bg="green")

#Slope vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$fixed.slope, putative.nongrower.metrics3$corr.free.slope)), max(c(putative.nongrower.metrics3$fixed.slope, putative.nongrower.metrics3$corr.free.slope)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Slope")
abline(h=1)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.slope, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.slope, pch=21, col="black", bg="green")

#***Intercept vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$fixed.intercept, putative.nongrower.metrics3$corr.free.intercept)), max(c(putative.nongrower.metrics3$fixed.intercept, putative.nongrower.metrics3$corr.free.intercept)))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.intercept, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.intercept, pch=21, col="black", bg="green")

#*****Difference in slope (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.slope - putative.nongrower.metrics3$fixed.slope), max(putative.nongrower.metrics3$corr.free.slope - putative.nongrower.metrics3$fixed.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in slope")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.slope - putative.nongrower.metrics3$fixed.slope, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - fixed) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.intercept - putative.nongrower.metrics3$fixed.intercept), max(putative.nongrower.metrics3$corr.free.intercept - putative.nongrower.metrics3$fixed.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.intercept - putative.nongrower.metrics3$fixed.intercept, pch=21, col="black", bg="skyblue")

#Difference in intercept (corrected-free - zero) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.intercept - 0), max(putative.nongrower.metrics3$corr.free.intercept - 0))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in intercept")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.intercept - 0, pch=21, col="black", bg="skyblue")

#Slope vs intercept:
XLIM <- c(min(c(putative.nongrower.metrics3$fixed.intercept, putative.nongrower.metrics3$corr.free.intercept)), max(c(putative.nongrower.metrics3$fixed.intercept, putative.nongrower.metrics3$corr.free.intercept)))
YLIM <- c(min(c(putative.nongrower.metrics3$fixed.slope, putative.nongrower.metrics3$corr.free.slope)), max(c(putative.nongrower.metrics3$fixed.slope, putative.nongrower.metrics3$corr.free.slope)))
plot(x=0, y=1, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics3$fixed.intercept, y=putative.nongrower.metrics3$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics3$corr.free.intercept, y=putative.nongrower.metrics3$corr.free.slope, pch=21, col="black", bg="green")

#Slope vs intercept (zoomed in):
plot(x=0, y=1, pch=3, col="red", xlim=c(-0.02, 0.02), ylim=c(0.99, 1.01), xlab="Intercept", ylab="Slope")
points(x=putative.nongrower.metrics3$fixed.intercept, y=putative.nongrower.metrics3$fixed.slope, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics3$corr.free.intercept, y=putative.nongrower.metrics3$corr.free.slope, pch=21, col="black", bg="green")

#Slope of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics3$fixed.resid.slope), max(putative.nongrower.metrics3$fixed.resid.slope))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Slope of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs row'

#Intercept of residuals vs row:
YLIM <- c(min(putative.nongrower.metrics3$fixed.resid.intercept), max(putative.nongrower.metrics3$fixed.resid.intercept))
plot(x=0, y=0, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Intercept of residuals")
abline(h=0)
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$fixed.resid.intercept, pch=21, col="black", bg="white")
#exactly the same info as 'intercept vs row'

#Slope of residuals vs intercept of residuals:
XLIM <- c(min(putative.nongrower.metrics3$fixed.resid.intercept), max(putative.nongrower.metrics3$fixed.resid.intercept))
YLIM <- c(min(putative.nongrower.metrics3$fixed.resid.slope), max(putative.nongrower.metrics3$fixed.resid.slope))
plot(x=0, y=0, pch=3, col="red", xlim=XLIM, ylim=YLIM, xlab="Intercept of residuals", ylab="Slope of residuals")
points(x=putative.nongrower.metrics3$fixed.resid.intercept, y=putative.nongrower.metrics3$fixed.resid.slope, pch=21, col="black", bg="white")
#exactly the same info as 'slope vs intercept'

#Empirical SD vs mean (uncorrected x = unlabeled; uncorrected fixed y = labeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$fixed.mean.Y, putative.nongrower.metrics3$corr.free.mean.Y)), max(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$fixed.mean.Y, putative.nongrower.metrics3$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$fixed.sd.Y, putative.nongrower.metrics3$corr.free.sd.Y)), max(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$fixed.sd.Y, putative.nongrower.metrics3$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics3$mean.X, y=putative.nongrower.metrics3$sd.X, pch=21, col="black", bg="white")
points(x=putative.nongrower.metrics3$fixed.mean.Y, y=putative.nongrower.metrics3$fixed.sd.Y, pch=21, col="black", bg="yellow")
points(x=putative.nongrower.metrics3$corr.free.mean.Y, y=putative.nongrower.metrics3$corr.free.sd.Y, pch=21, col="black", bg="green")

#Empirical SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$corr.free.mean.Y)), max(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$corr.free.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$corr.free.sd.Y)), max(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$corr.free.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics3$mean.X, y=putative.nongrower.metrics3$sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics3$mean.X[1:(dim(putative.nongrower.metrics3)[1]-1)], y0=putative.nongrower.metrics3$sd.X[1:(dim(putative.nongrower.metrics3)[1]-1)], x1=putative.nongrower.metrics3$mean.X[2:dim(putative.nongrower.metrics3)[1]], y1=putative.nongrower.metrics3$sd.X[2:dim(putative.nongrower.metrics3)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics3$corr.free.mean.Y, y=putative.nongrower.metrics3$corr.free.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics3$corr.free.mean.Y[1:(dim(putative.nongrower.metrics3)[1]-1)], y0=putative.nongrower.metrics3$corr.free.sd.Y[1:(dim(putative.nongrower.metrics3)[1]-1)], x1=putative.nongrower.metrics3$corr.free.mean.Y[2:dim(putative.nongrower.metrics3)[1]], y1=putative.nongrower.metrics3$corr.free.sd.Y[2:dim(putative.nongrower.metrics3)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Empirical means vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$corr.free.mean.Y)), max(c(putative.nongrower.metrics3$mean.X, putative.nongrower.metrics3$corr.free.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Mean")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.mean.Y, pch=21, col="black", bg="green")
# mean.X is the same as corr.free.mean.Y if intercept correction is used

#Empirical SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$corr.free.sd.Y)), max(c(putative.nongrower.metrics3$sd.X, putative.nongrower.metrics3$corr.free.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="SD")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.sd.Y, pch=21, col="black", bg="green")

#Diff in empirical mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.mean.Y - putative.nongrower.metrics3$mean.X), max(putative.nongrower.metrics3$corr.free.mean.Y - putative.nongrower.metrics3$mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in mean")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.mean.Y-putative.nongrower.metrics3$mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in empirical means are essentially all zero if intercept correction is used

#*****Diff in empirical SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.sd.Y - putative.nongrower.metrics3$sd.X), max(putative.nongrower.metrics3$corr.free.sd.Y - putative.nongrower.metrics3$sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in SD")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.sd.Y-putative.nongrower.metrics3$sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted SD vs mean (uncorrected x = unlabeled; corrected free y = labeled):
XLIM <- c(min(c(putative.nongrower.metrics3$norm.mean.X, putative.nongrower.metrics3$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics3$norm.mean.X, putative.nongrower.metrics3$corr.free.norm.mean.Y)))
YLIM <- c(min(c(putative.nongrower.metrics3$norm.sd.X, putative.nongrower.metrics3$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics3$norm.sd.X, putative.nongrower.metrics3$corr.free.norm.sd.Y)))
plot(x=0, y=0, type="n", xlim=XLIM, ylim=YLIM, xlab="Mean", ylab="SD")
points(x=putative.nongrower.metrics3$norm.mean.X, y=putative.nongrower.metrics3$norm.sd.X, pch=21, col="black", bg="white")
arrows(x0=putative.nongrower.metrics3$norm.mean.X[1:(dim(putative.nongrower.metrics3)[1]-1)], y0=putative.nongrower.metrics3$norm.sd.X[1:(dim(putative.nongrower.metrics3)[1]-1)], x1=putative.nongrower.metrics3$norm.mean.X[2:dim(putative.nongrower.metrics3)[1]], y1=putative.nongrower.metrics3$norm.sd.X[2:dim(putative.nongrower.metrics3)[1]], lwd=1, length=0.05, angle=30, code=2, col="black")
points(x=putative.nongrower.metrics3$corr.free.norm.mean.Y, y=putative.nongrower.metrics3$corr.free.norm.sd.Y, pch=21, col="black", bg="green")
arrows(x0=putative.nongrower.metrics3$corr.free.norm.mean.Y[1:(dim(putative.nongrower.metrics3)[1]-1)], y0=putative.nongrower.metrics3$corr.free.norm.sd.Y[1:(dim(putative.nongrower.metrics3)[1]-1)], x1=putative.nongrower.metrics3$corr.free.norm.mean.Y[2:dim(putative.nongrower.metrics3)[1]], y1=putative.nongrower.metrics3$corr.free.norm.sd.Y[2:dim(putative.nongrower.metrics3)[1]], lwd=1, length=0.05, angle=30, code=2, col="blue")

#Normal-fitted means vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$norm.mean.X, putative.nongrower.metrics3$corr.free.norm.mean.Y)), max(c(putative.nongrower.metrics3$norm.mean.X, putative.nongrower.metrics3$corr.free.norm.mean.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted mean")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$norm.mean.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.norm.mean.Y, pch=21, col="black", bg="green")
# norm.mean.X is the same as corr.free.norm.mean.Y if norm-fit correction is used

#Normal-fitted SD vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$norm.sd.X, putative.nongrower.metrics3$corr.free.norm.sd.Y)), max(c(putative.nongrower.metrics3$norm.sd.X, putative.nongrower.metrics3$corr.free.norm.sd.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted SD")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$norm.sd.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.norm.sd.Y, pch=21, col="black", bg="green")

#***Diff in normal-fitted mean (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.norm.mean.Y - putative.nongrower.metrics3$norm.mean.X), max(putative.nongrower.metrics3$corr.free.norm.mean.Y - putative.nongrower.metrics3$norm.mean.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted mean")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.norm.mean.Y-putative.nongrower.metrics3$norm.mean.X, pch=21, col="black", bg="skyblue")
abline(h=0)
#difference in normal-fitted means are essentially all zero if normal-fit correction is used

#***Diff in normal-fitted SD (labeled - unlabeled) vs row:
YLIM <- c(min(putative.nongrower.metrics3$corr.free.norm.sd.Y - putative.nongrower.metrics3$norm.sd.X), max(putative.nongrower.metrics3$corr.free.norm.sd.Y - putative.nongrower.metrics3$norm.sd.X))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Difference in normal-fitted SD")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.norm.sd.Y-putative.nongrower.metrics3$norm.sd.X, pch=21, col="black", bg="skyblue")
abline(h=0)

#Normal-fitted NLL vs row:
YLIM <- c(min(c(putative.nongrower.metrics3$norm.NLL.X, putative.nongrower.metrics3$corr.free.norm.NLL.Y)), max(c(putative.nongrower.metrics3$norm.NLL.X, putative.nongrower.metrics3$corr.free.norm.NLL.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted NLL")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$norm.NLL.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=putative.nongrower.metrics3$corr.free.norm.NLL.Y, pch=21, col="black", bg="green")

#Normal-fitted AICc (attempts to correct for sample size) vs row:
k <- 2
AICc.X <- (2*k) + (2*putative.nongrower.metrics3$norm.NLL.X) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics3$N-k-2))
AICc.Y <- (2*k) + (2*putative.nongrower.metrics3$corr.free.norm.NLL.Y) + ((2*(k+1)*(k+2))/(putative.nongrower.metrics3$N-k-2))
YLIM <- c(min(c(AICc.X, AICc.Y)), max(c(AICc.X, AICc.Y)))
plot(x=0, y=1, type="n", xlim=c(1, dim(putative.nongrower.metrics3)[1]), ylim=YLIM, xlab="Row", ylab="Normal fitted AICc")
points(x=1:dim(putative.nongrower.metrics3)[1], y=AICc.X, pch=21, col="black", bg="white")
points(x=1:dim(putative.nongrower.metrics3)[1], y=AICc.Y, pch=21, col="black", bg="green")




#Set a threshold percentile for identifying a set of potential non-growers according to a subset of selected metrics:
td.quantile.threshold <- 0.10

#Find the rows with the lowest absolute value of difference in slope (corrected-free - fixed):
td.abs.diff.slope.threshold <- quantile(x=abs(putative.nongrower.metrics3$corr.free.slope - putative.nongrower.metrics3$fixed.slope), probs=td.quantile.threshold)
row.set1 <- which(abs(putative.nongrower.metrics3$corr.free.slope - putative.nongrower.metrics3$fixed.slope) <= td.abs.diff.slope.threshold)

#Find the rows with the lowest absolute value of difference in normal-fitted SD (labeled - unlabeled):
td.abs.diff.norm.SD.threshold <- quantile(x=abs(putative.nongrower.metrics3$corr.free.norm.sd.Y-putative.nongrower.metrics3$norm.sd.X), probs=td.quantile.threshold)
row.set2 <- which(abs(putative.nongrower.metrics3$corr.free.norm.sd.Y-putative.nongrower.metrics3$norm.sd.X) <= td.abs.diff.norm.SD.threshold)

#Find the rows with the lowest absolute value of difference in empirical SD (labeled - unlabeled):
td.abs.diff.empir.SD.threshold <- quantile(x=abs(putative.nongrower.metrics3$corr.free.sd.Y-putative.nongrower.metrics3$sd.X), probs=td.quantile.threshold)
row.set3 <- which(abs(putative.nongrower.metrics3$corr.free.sd.Y-putative.nongrower.metrics3$sd.X) <= td.abs.diff.empir.SD.threshold)

#Find the rows with the lowest absolute value of difference in empirical mean (labeled - unlabeled):
td.abs.diff.empir.mean.threshold <- quantile(x=abs(putative.nongrower.metrics3$corr.free.mean.Y-putative.nongrower.metrics3$mean.X), probs=td.quantile.threshold)
row.set4 <- which(abs(putative.nongrower.metrics3$corr.free.mean.Y-putative.nongrower.metrics3$mean.X) <= td.abs.diff.empir.mean.threshold)


freq.of.rows <- as.data.frame(table(c(row.set1, row.set2, row.set3, row.set4)))
names(freq.of.rows) <- c("row", "freq")
freq.of.rows$row <- as.numeric(as.character(freq.of.rows$row))
freq.of.rows$abs.diff.slope <- abs(putative.nongrower.metrics3$corr.free.slope[freq.of.rows$row] - putative.nongrower.metrics3$fixed.slope[freq.of.rows$row])
freq.of.rows$abs.diff.norm.SD <- abs(putative.nongrower.metrics3$corr.free.norm.sd.Y[freq.of.rows$row]-putative.nongrower.metrics3$norm.sd.X[freq.of.rows$row])
freq.of.rows$abs.diff.empir.SD <- abs(putative.nongrower.metrics3$corr.free.sd.Y[freq.of.rows$row]-putative.nongrower.metrics3$sd.X[freq.of.rows$row])
freq.of.rows$abs.diff.empir.mean <- abs(putative.nongrower.metrics3$corr.free.mean.Y[freq.of.rows$row]-putative.nongrower.metrics3$mean.X[freq.of.rows$row])
freq.of.rows$norm.correction <- putative.nongrower.metrics$fixed.norm.mean.Y[freq.of.rows$row] - putative.nongrower.metrics$norm.mean.X[freq.of.rows$row]
freq.of.rows

freq.of.rows$row[freq.of.rows$freq == max(freq.of.rows$freq)]
freq.of.rows$row[freq.of.rows$abs.diff.slope == min(freq.of.rows$abs.diff.slope)]
freq.of.rows$row[freq.of.rows$abs.diff.norm.SD == min(freq.of.rows$abs.diff.norm.SD)]
freq.of.rows$row[freq.of.rows$abs.diff.empir.SD == min(freq.of.rows$abs.diff.empir.SD)]
freq.of.rows$row[freq.of.rows$abs.diff.empir.mean == min(freq.of.rows$abs.diff.empir.mean)]

plot(x=freq.of.rows$row, y=freq.of.rows$norm.correction)
#if get >1 row, then go for lowest abs.diff.norm.SD, then lowest abs.diff.slope in case of ties?
#Or, jsut go for lowest abs.diff.norm.SD, then lowest abs.diff.slope in case of ties right off the bat?












graphics.off()






#Create a function to extract the sequence of taxa added or removed at each iteration:
  get.seq.taxa.nums <- function(DATA){
  seq.nums <- gsub(pattern="taxon\\.(.*)", replacement="\\1", x=names(DATA), perl=TRUE)
  seq.nums[seq.nums == "none"] <- "0"
  as.numeric(seq.nums)
}

#Get the sequence of taxa added and removed at each iteration for both algorithms:
get.seq.taxa.nums(taxa.in)
get.seq.taxa.nums(taxa.out)
get.seq.taxa.nums(taxa.in2)
get.seq.taxa.nums(taxa.out2)

#Sequence of taxa added or removed is the same (as it should be) within each algorithm:
sum(get.seq.taxa.nums(taxa.in) != get.seq.taxa.nums(taxa.out))
sum(get.seq.taxa.nums(taxa.in2) != get.seq.taxa.nums(taxa.out2))

#Compare the sequence of taxa added or removed across the two algorithms:
sum(get.seq.taxa.nums(taxa.in)[2:length(get.seq.taxa.nums(taxa.in))] != get.seq.taxa.nums(taxa.in2)[length(get.seq.taxa.nums(taxa.in2)):2])
plot(x=get.seq.taxa.nums(taxa.in)[2:length(get.seq.taxa.nums(taxa.in))], y=get.seq.taxa.nums(taxa.in2)[length(get.seq.taxa.nums(taxa.in2)):2], xlab="Top-down sequence", ylab="Bottom-up sequence")
abline(a=0, b=1, col="red")
#They are the same






length(intersect(taxa.in[,1], taxa.in2[,59]))


intersect(taxa.in[,44][!is.na(taxa.in[,44])], taxa.in2[,15][!is.na(taxa.in2[,15])]) == overlap.test$a3

library(VennDiagram)

overlap.test <- calculate.overlap(x=list("top.down"=taxa.in[,44][!is.na(taxa.in[,44])], "bottom.up"=taxa.in2[,15][!is.na(taxa.in2[,15])]))
overlap.test
graphics.off()
draw.pairwise.venn(area1=length(overlap.test$a1), area2=length(overlap.test$a2), cross.area=length(overlap.test$a3))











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



