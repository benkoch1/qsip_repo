#Define a function to plot taxon-specific density curves (i.e., 16S copies vs density for each individual taxon):
#Note: can only pass this function data.frames containing two contrasting isotopes at a time (i.e., 12C vs 13C or 16O vs 18O or 14N vs 15N, not all in the one passed data frame at once)


taxon.density.plots <- function(DATA, taxon.cols, vars=c("density.g.ml", "rep", "isotope"), filename="", path="qSIP_output/Figures/", constant.y.axis=TRUE, pts=TRUE){
  pdf(file=paste(path, filename, ".pdf", sep=""), width=24, height=18.5)
  par(mfrow=c(10, 12))
  par(mai=c(0.44,0.57,0.22,0.11), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
  par(bg="gray60")
  iso1.ink <- rev(c("#edf8fb", "#b2e2e2", "#66c2a4", "#2ca25f", "#006d2c"))   #from ColorBrewer
  iso2.ink <- rev(c("#ffffb2", "#fecc5c", "#fd8d3c", "#f03b20", "#bd0026"))   #from ColorBrewer

  DATA[,vars[3]] <- factor(DATA[,vars[3]])
  for (i in 1:length(taxon.cols)){
    #Subset data:
      curr.taxon <- data.frame(DATA[,vars[1]], DATA[,vars[2]], DATA[,vars[3]], copies=DATA[,taxon.cols[i]])
      names(curr.taxon)[1:3] <- vars
      curr.taxon.iso1 <- curr.taxon[curr.taxon[,vars[3]] == as.character(levels(factor(curr.taxon[,vars[3]]))[1]),]
      curr.taxon.iso1 <- as.data.frame(lapply(curr.taxon.iso1, function(x) if(is.factor(x)) factor(x) else x))   #Convert the factor columns to factor
      curr.taxon.iso1 <- curr.taxon.iso1[order(curr.taxon.iso1[, vars[1]]),]
      curr.taxon.iso2 <- curr.taxon[curr.taxon[,vars[3]] == as.character(levels(factor(curr.taxon[,vars[3]]))[2]),]
      curr.taxon.iso2 <- as.data.frame(lapply(curr.taxon.iso2, function(x) if(is.factor(x)) factor(x) else x))   #Convert the factor columns to factor
      curr.taxon.iso2 <- curr.taxon.iso2[order(curr.taxon.iso2[, vars[1]]),]
    #Plot:
      #Set axis limits:
        if (constant.y.axis == TRUE){
          X.MIN <- min(DATA[,vars[1]], na.rm=TRUE)
          X.MAX <- max(DATA[,vars[1]], na.rm=TRUE)
          Y.MIN <- 0
          Y.MAX <- max(DATA[,taxon.cols], na.rm=TRUE)
        }  else  if (constant.y.axis == FALSE){
          X.MIN <- min(DATA[,vars[1]], na.rm=TRUE)
          X.MAX <- max(DATA[,vars[1]], na.rm=TRUE)
          Y.MIN <- 0
          Y.MAX <- max(c(curr.taxon.iso1$copies, curr.taxon.iso2$copies), na.rm=TRUE)
        }
      plot(x=0, y=0, bty="l", type="n", xlim=c(X.MIN, X.MAX), ylim=c(Y.MIN, Y.MAX), xaxt="n", yaxt="n", xlab="", ylab="", main="")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext("Density (g/ml)", side=1, line=1.35, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("16S copies ul"^-1, sep="")), side=2, line=2.4, cex=0.75)
        if (i == 1){
          par(xpd=NA)
          legend(x=X.MAX+(0.04*(X.MAX-X.MIN)), y=Y.MAX+(0.04*(Y.MAX-Y.MIN)), legend=c(unique(as.character(curr.taxon.iso1[, vars[3]])), unique(as.character(curr.taxon.iso2[, vars[3]]))), col=c(iso1.ink[1], iso2.ink[1]), pt.bg=c(iso1.ink[1], iso2.ink[1]), pch=c(21,24), pt.cex=0.4, lwd=1, bty="o", cex=0.6, xjust=1, yjust=1)
          # legend(x=X.MIN-(0.04*(X.MAX-X.MIN)), y=Y.MAX+(0.04*(Y.MAX-Y.MIN)), legend=c(unique(as.character(curr.taxon.iso1[, vars[3]])), unique(as.character(curr.taxon.iso2[, vars[3]]))), col=c(iso1.ink[1], iso2.ink[1]), pt.bg=c(iso1.ink[1], iso2.ink[1]), pch=c(21,24), pt.cex=0.4, lwd=1, bty="o", cex=0.6, xjust=0, yjust=1)
          par(xpd=FALSE)
        }
        mtext(paste("Taxon ", names(DATA)[taxon.cols[i]], sep=""), side=3, line=0, cex=1)
      for (j in 1:length(levels(factor(curr.taxon.iso1[,vars[2]])))){   #plot first isotope reps in one color
        lines(x=curr.taxon.iso1[curr.taxon.iso1[, vars[2]] == levels(factor(curr.taxon.iso1[,vars[2]]))[j], vars[1]], y=curr.taxon.iso1$copies[curr.taxon.iso1[, vars[2]] == levels(factor(curr.taxon.iso1[,vars[2]]))[j]], lwd=1, col=iso1.ink[j])
        if (pts == TRUE){
          points(x=curr.taxon.iso1[curr.taxon.iso1[, vars[2]] == levels(factor(curr.taxon.iso1[,vars[2]]))[j], vars[1]], y=curr.taxon.iso1$copies[curr.taxon.iso1[, vars[2]] == levels(factor(curr.taxon.iso1[,vars[2]]))[j]], pch=21, bg=iso1.ink[j], col=iso1.ink[j], cex=0.4)
        }
      }
      for (j in 1:length(levels(factor(curr.taxon.iso2[,vars[2]])))){   #plot second isotope reps in another color
        lines(x=curr.taxon.iso2[curr.taxon.iso2[, vars[2]] == levels(factor(curr.taxon.iso2[,vars[2]]))[j], vars[1]], y=curr.taxon.iso2$copies[curr.taxon.iso2[, vars[2]] == levels(factor(curr.taxon.iso2[,vars[2]]))[j]], lwd=1, col=iso2.ink[j])
        if (pts == TRUE){
          points(x=curr.taxon.iso2[curr.taxon.iso2[, vars[2]] == levels(factor(curr.taxon.iso2[,vars[2]]))[j], vars[1]], y=curr.taxon.iso2$copies[curr.taxon.iso2[, vars[2]] == levels(factor(curr.taxon.iso2[,vars[2]]))[j]], pch=24, bg=iso2.ink[j], col=iso2.ink[j], cex=0.4)      
        }
      }
  }
  
  dev.off()   #close the pdf device
}



