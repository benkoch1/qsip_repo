#Calculates tube-level WAD correction values and applies them to each replicate of the specified unlabeled treatments using WADS of the taxa common to ALL replicates of ALL treatments (unlabeled and labeled) specificed in the function call
#And summarizes the unlabeled correction (though it does not actually apply it to the raw data)
#input: a list of the same form as the output from 'WAD.by.taxon.func'; there are two data frames: (1) observed WADs by taxa (rows) for each relicate (column) and (2) a table giving the IDs of the replicates associated with each treatment
#treatments must be subsets of those included in LIST
#requires the function 'fit.norm.func'


      #Select the data for the tube-offset correction analysis:
      LIST=WAD.by.taxon.GL
      unlab.tmts=c("16O.GL", "12C.GL", "12C_N.GL")
      lab.tmts=c("18O.GL")
      CI=0.90

#MAKE THE DEFAULT TO INCLUDE ALL LABELED AND UNLABELED TREATMENTS (FOR DETERIMINGIN TAXA TO INCLUDE IN CALCS)
#DEAL WITH THE GRAPHS WITHIN THIS FUNCTION

find.unlabeled.correction <- function(LIST, unlab.tmts, lab.tmts, CI=0.90){
  treatments <- c(unlab.tmts, lab.tmts)
  obs.wads.by.taxon <- LIST[[1]]
  reps.by.trt <- LIST[[2]]
  
  #Throw an error if the treatments aren't included in the data:
  if (sum(!(treatments %in% reps.by.trt[,1])) > 0){
    stop("at least one of the specified treatments does not occur in the data")
  }
  
  #Subset the data to include only those treatments specified:
  reps.by.trt <- reps.by.trt[reps.by.trt[,1] %in% treatments,]
    reps.by.trt[,1] <- factor(reps.by.trt[,1])
    reps.by.trt$R1 <- factor(reps.by.trt$R1)
    reps.by.trt$R2 <- factor(reps.by.trt$R2)
    reps.by.trt$R3 <- factor(reps.by.trt$R3)
  curr.data <- cbind(taxon=obs.wads.by.taxon[,1], obs.wads.by.taxon[,names(obs.wads.by.taxon) %in% as.character(unlist(reps.by.trt[,2:4]))])
  
  #Remove any taxon that does not occur in all replicates of all specified treatments (unlabeled & labeled combined):
  curr.data <- curr.data[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == 0, ]
  curr.data$taxon <- factor(curr.data$taxon)
  
  #Verify that there are no longer any missing taxa from tubes in the full dataset (commented-out):
  # apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum)   #The number of replicates in curr.data for which a given taxon does not occur
  # sort(apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum))   #The number of replicates in curr.data for which a given taxon does not occur
  # curr.data$taxon[apply(is.na(curr.data[2:dim(curr.data)[2]]), 1, sum) == dim(curr.data)[2]-1]   #Those taxa that do not occur in at least one of the replicates of curr.data after filtering missing taxa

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

  #Find the rank-order of taxa in each tube (ranked by WAD) & add this info to the dataframe of WADs by tube (actually creates a new dataframe with WADs & ranks):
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
      counter <- counter + 1
    }
  }
  curr.data.orders <- data.frame(rep.orders, curr.data)
  names(curr.data.orders) <- c(names(rep.orders), names(curr.data))
  for (i in 2:dim(curr.data)[2]){
    rep.name <- as.character(names(reps.by.trt[2:dim(reps.by.trt)[2]])[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 2, sum) == 1])
    tmt.name <- as.character(reps.by.trt[apply(reps.by.trt[,2:dim(reps.by.trt)[2]] == as.character(names(curr.data)[i]), 1, sum) == 1, 1])
    names(curr.data.orders)[curr.num.reps+i] <- paste(rep.name, tmt.name, sep=".")
  }

  #Select the (unlabeled) treatments to include in a global average:
  tmts.to.average <- unlab.tmts
  #Get the rank-order of taxa according to mean WAD across unlabeled replicates & add this to the dataframe:
  d <- curr.data[, as.character(names(curr.data)) %in% as.character(unlist(reps.by.trt[reps.by.trt[,1] %in% tmts.to.average, 2:dim(reps.by.trt)[2]]))]
  m <- apply(d, 1, mean, na.rm=TRUE)
  o <- order(m)
  r <- m[o]
  s <- order(r)
  mean.order <- s[order(o)]
  assign(x=paste("mean", "unlab", "WAD", "order", sep="."), value=mean.order)
  curr.data.orders <- data.frame(mean.unlab.WAD.order, curr.data.orders)

  #Create a dataframe containing only the WADs for all replicates of the unlabeled treatments:
  max.reps.trt <- dim(reps.by.trt)[2] - 1
  rep.nums <- paste("R", 1:max.reps.trt, sep="")
  tmts.to.average.col.names <- as.vector(outer(rep.nums, tmts.to.average, paste, sep="."))
  unlab.WADs <- curr.data.orders[, names(curr.data.orders) %in% tmts.to.average.col.names]

  #Verify that there are no longer any missing taxa from tubes in only the subset of unlabeled treatments (commented-out):
  # sort(apply(unlab.WADs, 1, function(x) sum(is.na(x))))

  #Fit a normal cdf to all unlabeled WADs arranged according to mean WAD across unlabeled reps:
  #There are two alternative ways of doing this; the second one yields crazy-high variance (so it is commented-out):
    # (1) Normal cdf fit to the mean of all unlabeled data (takes several seconds to compute):
    new.order <- order(curr.data.orders$mean.unlab.WAD.order)
    unlab.WADs.norm.fit <- fit.norm.func(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], z=curr.data.orders$mean.unlab.WAD.order[new.order]/max(curr.data.orders$mean.unlab.WAD.order), CI=CI)
    # (2) Normal cdf fit to all unlabeled data points (takes several minutes to compute):
    # unlab.WADs.norm.fit.all <- fit.norm.func(x=as.numeric(unlist(unlab.WADs)), z=rep(curr.data.orders$mean.unlab.WAD.order[new.order], dim(unlab.WADs)[2])/max(curr.data.orders$mean.unlab.WAD.order), CI=CI)

  #Fit a normal cdf to the data (arranged according to mean WAD across reps) within each unlabeled tube; also include the global unlabeled mean from above (takes several minutes to compute):
  WAD.norm.fit.parms <- data.frame(matrix(NA, nrow=dim(unlab.WADs)[2]+1, ncol=7))
  names(WAD.norm.fit.parms) <- c("trt", "tube", "rep", "tcode", "mean", "stdev", "NLL")
    #Global mean of all unlabeled tubes (normal cdf fit to the taxon-means of all unlabeled data):
    WAD.norm.fit.parms$trt[1] <- "unlabeled"
    WAD.norm.fit.parms$tube[1] <- "global"
    WAD.norm.fit.parms$rep[1] <- "G"
    WAD.norm.fit.parms$tcode[1] <- "G.unlab"
    WAD.norm.fit.parms$mean[1] <- unlab.WADs.norm.fit$mean
    WAD.norm.fit.parms$stdev[1] <- unlab.WADs.norm.fit$stdev
    WAD.norm.fit.parms$NLL[1] <- unlab.WADs.norm.fit$NLL
    #Calculate parameters for each tube:
    trt.names <- gsub(pattern="^(R\\d+)\\.(.+)$", replacement="\\2", x=names(unlab.WADs), perl=TRUE)   #pull out just the treatment names
    rep.names <- gsub(pattern="^(R\\d+)\\.(.+)$", replacement="\\1", x=names(unlab.WADs), perl=TRUE)   #pull out just the replicate names
    for (i in 2:(dim(unlab.WADs)[2]+1)){
      trt.name <- trt.names[i-1]
      rep.name <- rep.names[i-1]
      WADs.norm.fit.temp <- fit.norm.func(x=eval(parse(text=paste("curr.data.orders$", rep.name, ".", trt.name, sep="")))[new.order], z=curr.data.orders$mean.unlab.WAD.order[new.order]/max(curr.data.orders$mean.unlab.WAD.order), CI=CI)
      WAD.norm.fit.parms$trt[i] <- trt.name
      WAD.norm.fit.parms$tube[i] <- as.character(reps.by.trt[as.character(reps.by.trt[,1]) == trt.name, names(reps.by.trt) == rep.name])
      WAD.norm.fit.parms$rep[i] <- rep.name
      WAD.norm.fit.parms$tcode[i] <- paste(rep.name, trt.name, sep=".")
      WAD.norm.fit.parms$mean[i] <- WADs.norm.fit.temp$mean
      WAD.norm.fit.parms$stdev[i] <- WADs.norm.fit.temp$stdev
      WAD.norm.fit.parms$NLL[i] <- WADs.norm.fit.temp$NLL
      rm(rep.name, trt.name, WADs.norm.fit.temp)
    }
    #Re-order the rows in 'WAD.norm.fit.parms':
    WAD.norm.fit.parms <- WAD.norm.fit.parms[order(WAD.norm.fit.parms$trt, decreasing=TRUE), ]

  #For each unlabeled replicate, calculate the shift from the global unlabeled mean and apply that shift to get the "corrected mean":
  WAD.norm.fit.parms$shift.mean <- WAD.norm.fit.parms$mean - WAD.norm.fit.parms$mean[WAD.norm.fit.parms$tcode == "G.unlab"]
  WAD.norm.fit.parms$corr.mean <- WAD.norm.fit.parms$mean - WAD.norm.fit.parms$shift.mean

  #Correct the summarized data (WADs by taxon) using the shifts identified here:
  #(Note that this DOES NOT correct the raw data)
  WAD.norm.fit.parms.temp <- WAD.norm.fit.parms[WAD.norm.fit.parms$shift.mean != 0 & !is.na(WAD.norm.fit.parms$shift.mean),]
  row.names(WAD.norm.fit.parms.temp) <- 1:dim(WAD.norm.fit.parms.temp)[1]
  unlab.corr <- data.frame(matrix(NA, nrow=dim(curr.data.orders)[1], ncol=dim(WAD.norm.fit.parms.temp)[1]))
  for (i in 1:dim(WAD.norm.fit.parms.temp)[1]){
    names(unlab.corr)[i] <- paste(WAD.norm.fit.parms.temp$tcode[i], "corr", sep=".")
    unlab.corr[,i] <- curr.data.orders[, names(curr.data.orders) == WAD.norm.fit.parms.temp$tcode[i]] - WAD.norm.fit.parms.temp$shift.mean[i]
  }
  curr.data.corr <- data.frame(curr.data.orders, unlab.corr)

  list(unlab.WAD.norm.fit.parms=WAD.norm.fit.parms, curr.data.corr=curr.data.corr)
}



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
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="wheat")
#Unlabeled average:
  # points(x=apply(unlab.WADs, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
  y <- pnorm(q=x, mean=unlab.WADs.norm.fit$mean, sd=unlab.WADs.norm.fit$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
#   y <- pnorm(q=x, mean=unlab.WADs.norm.fit.all$mean, sd=unlab.WADs.norm.fit.all$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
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
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(unlab.WADs, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
  y <- pnorm(q=x, mean=unlab.WADs.norm.fit$mean, sd=unlab.WADs.norm.fit$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
#   y <- pnorm(q=x, mean=unlab.WADs.norm.fit.all$mean, sd=unlab.WADs.norm.fit.all$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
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
  points(x=curr.data.orders$R1.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.orders$R2.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.orders$R3.16O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.orders$R2.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.orders$R3.16O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.orders$R1.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.orders$R2.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.orders$R3.12C.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.orders$R2.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.orders$R3.12C.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.orders$R1.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.orders$R2.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.orders$R3.12C_N.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.orders$R2.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.orders$R3.12C_N.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="wheat")
#18.O.GL
  points(x=curr.data.orders$R1.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.orders$R2.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.orders$R3.18O.GL, y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  # lines(x=curr.data.orders$R1.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.orders$R2.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.orders$R3.18O.GL[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(unlab.WADs, 1, mean, na.rm=TRUE), y=curr.data.orders$mean.unlab.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.orders$mean.unlab.WAD.order)
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.orders$mean.unlab.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
  y <- pnorm(q=x, mean=unlab.WADs.norm.fit$mean, sd=unlab.WADs.norm.fit$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
# #Normal cdf fit to all unlabeled data points (with crazy-high variance):
#   x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
#   y <- pnorm(q=x, mean=unlab.WADs.norm.fit.all$mean, sd=unlab.WADs.norm.fit.all$stdev)*max(curr.data.orders$mean.unlab.WAD.order)
#   lines(x, y, lwd=3, col="black")
#   lines(x, y, lwd=2, col="skyblue1")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)

#Sorted graph of "corrected" unlabeled WADs -- taxon numbers are the same across tubes -- (only 16O replicates: 3 trts * 3 reps/trt = 9 tubes):
#White line = mean of unlabeled data
#Green line = normal cdf fit to the mean of all unlabeled data
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/Figures/RM_DIM_GL_WAD_by_taxon_corrected_unlabeled_tube_plots.pdf", width=6, height=7.74)
par(mai=c(0.44,0.57,0.22,1.60), cex=1, mex=0.75)        #set the margins (bottom, left, top, right) in inches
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
  points(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.corr$R2.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.corr$R3.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.corr$R2.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.corr$R1.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.corr$R2.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.corr$R3.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.corr$R2.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.corr$R3.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.corr$R1.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.corr$R2.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.corr$R3.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.corr$R2.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.corr$R3.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="wheat")
#Unlabeled average:
  # points(x=apply(unlab.WADs, 1, mean, na.rm=TRUE), y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
  y <- pnorm(q=x, mean=unlab.WADs.norm.fit$mean, sd=unlab.WADs.norm.fit$stdev)*max(curr.data.corr$mean.unlab.WAD.order)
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
  points(x=curr.data.corr$R1.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="green")
  points(x=curr.data.corr$R2.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="red")
  points(x=curr.data.corr$R3.16O.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="yellow")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="green")
  # lines(x=curr.data.corr$R2.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="red")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="black")
  # lines(x=curr.data.corr$R3.16O.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=1.5, col="yellow")
#12C.GL
  points(x=curr.data.corr$R1.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="purple")
  points(x=curr.data.corr$R2.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="blue")
  points(x=curr.data.corr$R3.12C.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="orange")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="purple")
  # lines(x=curr.data.corr$R2.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="blue")
  # lines(x=curr.data.corr$R3.12C.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="orange")
#12C_N.GL
  points(x=curr.data.corr$R1.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="cyan")
  points(x=curr.data.corr$R2.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="magenta")
  points(x=curr.data.corr$R3.12C_N.GL.corr, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="wheat")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="cyan")
  # lines(x=curr.data.corr$R2.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="magenta")
  # lines(x=curr.data.corr$R3.12C_N.GL.corr[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="wheat")
#18.O.GL
  points(x=curr.data.corr$R1.18O.GL, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="gray")
  points(x=curr.data.corr$R2.18O.GL, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="brown")
  points(x=curr.data.corr$R3.18O.GL, y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.7, col="black", bg="darkgoldenrod2")
  # new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  # lines(x=curr.data.corr$R1.18O.GL[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="gray")
  # lines(x=curr.data.corr$R2.18O.GL[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="brown")
  # lines(x=curr.data.corr$R3.18O.GL[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="darkgoldenrod2")
#Unlabeled average:
  # points(x=apply(unlab.WADs, 1, mean, na.rm=TRUE), y=curr.data.corr$mean.unlab.WAD.order, pch=21, cex=0.35, col="black", bg="black")
  new.order <- order(curr.data.corr$mean.unlab.WAD.order)
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=3, col="black")
  lines(x=apply(unlab.WADs, 1, mean, na.rm=TRUE)[new.order], y=curr.data.corr$mean.unlab.WAD.order[new.order], lwd=2, col="white")
#Normal cdf fit to the mean of all unlabeled data:
  x <- seq(min(unlab.WADs), max(unlab.WADs), 0.000001)
  y <- pnorm(q=x, mean=unlab.WADs.norm.fit$mean, sd=unlab.WADs.norm.fit$stdev)*max(curr.data.corr$mean.unlab.WAD.order)
  lines(x, y, lwd=3, col="black")
  lines(x, y, lwd=2, col="lawngreen")
#####}
dev.off()   #(run graph code through this line only if creating a pdf version of the plot)



