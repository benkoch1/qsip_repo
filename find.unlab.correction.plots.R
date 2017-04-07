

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
#(note: the three 16O reps are all black in this plot)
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

#Resorted graph of WADs -- taxon numbers are NOT the same across tubes -- (all replicates: 4 trts * 3 reps/trt = 12 tubes):
#####{
graphics.off()
# dev.new(width=6, height=7.74)
pdf(file="qSIP_output/WAD_by_taxon_resorted_tube_plots.pdf", width=6, height=11)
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



#NOT ADDED TO MAIN CODE:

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

