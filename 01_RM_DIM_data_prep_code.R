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








#Example of assigning new taxon ID's according to sorted WADs:
  set.seed(100)
  d <- sample(101:110, 10)
  o <- order(d)
  r <- d[o]
  d
  o
  r
  s <- order(r)
  s
  r[order(o)]
  s[order(o)]
  dat <- data.frame(new=s[order(o)], d=r[order(o)])
  dat
  dat[order(dat$new),]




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

#####{

#Unsorted line graph (all replicates):
graphics.off()
dev.new(width=6, height=7.74)
# pdf(file="qSIP_output/WAD_by_taxon_tube_plots.pdf", width=6, height=11)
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
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="green")
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="yellow")
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="red")
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="green")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="yellow")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="red")
#12C.GL
  # points(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="purple")
  # points(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="blue")
  # points(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="pink")
  lines(x=curr.data[,11], y=as.numeric(as.character(curr.data$taxon)), col="purple")
  lines(x=curr.data[,12], y=as.numeric(as.character(curr.data$taxon)), col="blue")
  lines(x=curr.data[,13], y=as.numeric(as.character(curr.data$taxon)), col="pink")
#12C_N.GL
  # points(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="grey")
  # points(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="grey50")
  # points(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="black")
  lines(x=curr.data[,3], y=as.numeric(as.character(curr.data$taxon)), col="grey")
  lines(x=curr.data[,4], y=as.numeric(as.character(curr.data$taxon)), col="grey50")
  lines(x=curr.data[,5], y=as.numeric(as.character(curr.data$taxon)), col="black")
#18O.GL
  # points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="magenta")
  # points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="cyan")
  # points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="orange")
  lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="magenta")
  lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="cyan")
  lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="orange")



#Unsorted line graph (only 16O and 18O replicates):
graphics.off()
dev.new(width=6, height=7.74)
# pdf(file="qSIP_output/WAD_by_taxon_tube_plots.pdf", width=6, height=11)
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
  # points(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="green")
  # points(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="yellow")
  # points(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), pch=21, cex=0.7, col="black", bg="red")
  lines(x=curr.data[,2], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,9], y=as.numeric(as.character(curr.data$taxon)), col="black")
  lines(x=curr.data[,10], y=as.numeric(as.character(curr.data$taxon)), col="black")
#18O.GL
  # points(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="magenta")
  # points(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="cyan")
  # points(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), pch=24, cex=0.7, col="black", bg="orange")
  lines(x=curr.data[,6], y=as.numeric(as.character(curr.data$taxon)), col="red")
  lines(x=curr.data[,7], y=as.numeric(as.character(curr.data$taxon)), col="pink")
  lines(x=curr.data[,8], y=as.numeric(as.character(curr.data$taxon)), col="orange")

#####}
graphics.off()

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
    # rep.orders[,counter] <- order(curr.data[, names(curr.data) == as.character(reps.by.trt[reps.by.trt[,1] == treatments[i], 1+j])])
    names(rep.orders)[counter] <- paste(names(reps.by.trt)[1+j], as.character(treatments[i]), "order", sep=".")
    counter <- counter+1
  }
}
head(rep.orders)


# R1.16O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R1[reps.by.trt$iso.treat.eco == "16O.GL"]])
# R2.16O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R2[reps.by.trt$iso.treat.eco == "16O.GL"]])
# R3.16O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R3[reps.by.trt$iso.treat.eco == "16O.GL"]])
# R1.18O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R1[reps.by.trt$iso.treat.eco == "18O.GL"]])
# R2.18O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R2[reps.by.trt$iso.treat.eco == "18O.GL"]])
# R3.18O.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R3[reps.by.trt$iso.treat.eco == "18O.GL"]])
# R1.12C.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R1[reps.by.trt$iso.treat.eco == "12C.GL"]])
# R2.12C.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R2[reps.by.trt$iso.treat.eco == "12C.GL"]])
# R3.12C.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R3[reps.by.trt$iso.treat.eco == "12C.GL"]])
# R1.12C_N.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R1[reps.by.trt$iso.treat.eco == "12C_N.GL"]])
# R2.12C_N.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R2[reps.by.trt$iso.treat.eco == "12C_N.GL"]])
# R3.12C_N.GL.order <- order(curr.data[, names(curr.data) == reps.by.trt$R3[reps.by.trt$iso.treat.eco == "12C_N.GL"]])
# tube.orders <- data.frame(R2.16O.GL.order, R3.16O.GL.order, R1.18O.GL.order, R2.18O.GL.order, R3.18O.GL.order, R1.12C.GL.order, R2.12C.GL.order, R3.12C.GL.order, R1.12C_N.GL.order, R2.12C_N.GL.order, R3.12C_N.GL.order)

curr.data.orders <- data.frame(rep.orders, curr.data)
names(curr.data.orders) <- c(names(rep.orders), names(curr.data))
counter <- 1
for (i in 1:length(treatments)){
  for (j in 1:(dim(reps.by.trt)[2]-1)){
    names(curr.data.orders)[counter+curr.num.reps+1] <- paste(names(reps.by.trt)[1+j], as.character(treatments[i]), sep=".")
    counter <- counter+1
  }
}





# curr.data.orders <- curr.data[R1.16O.GL.order,]




apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum)   #The number of replicates in curr.data for which a given taxon does not occurr
curr.data$taxon[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == dim(curr.data)[2]-1]   #Those taxa that do not occur in any of the replicates of curr.data



graphics.off()
dev.new(width=6, height=7.74)
# pdf(file="qSIP_output/WAD_by_taxon_tube_plots.pdf", width=6, height=11)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  x.min <- min(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  x.max <- max(curr.data[,2:dim(curr.data)[2]], na.rm=TRUE)
  AT.y <- seq(0, max(as.numeric(as.character(obs.wads.by.taxon$taxon))), 50)
plot(x=curr.data.orders[,1+(1+curr.num.reps)], y=curr.data.orders[,1], type="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max))
par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
mtext("Observed WAD", side=1, line=1.35, cex=0.75)
par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
axis(side=2, at=AT.y, labels=AT.y, tck=-0.015, las=1, cex.axis=0.6)
#16O.GL
  points(x=curr.data.orders[,1+(1+curr.num.reps)], y=curr.data.orders[,1], pch=21, cex=0.7, col="black", bg="green")




















source("WAD.by.taxon.tube.plot.R")
WAD.by.taxon.tube.plot(LIST=WAD.by.taxon.GL, treatments=c("16O.GL", "12C.GL", "12C_N.GL", "18O.GL"))









#All 32 treatment codes:
    # "12C_18O_N.GL" "12C_18O_N.MC" "12C_18O_N.PJ" "12C_18O_N.PP" "12C_18O.GL"   "12C_18O.MC"
    # "12C_18O.PJ"   "12C_18O.PP"   "12C_N.GL"     "12C_N.MC"     "12C_N.PJ"     "12C_N.PP"
    # "12C.GL"       "12C.MC"       "12C.PJ"       "12C.PP"       "13C_N.GL"     "13C_N.MC"
    # "13C_N.PJ"     "13C_N.PP"     "13C.GL"       "13C.MC"       "13C.PJ"       "13C.PP"
    # "16O.GL"       "16O.MC"       "16O.PJ"       "16O.PP"       "18O.GL"       "18O.MC"
    # "18O.PJ"       "18O.PP"



#Save workspace:
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/RM_DIM_01/.RData", envir=.GlobalEnv)



