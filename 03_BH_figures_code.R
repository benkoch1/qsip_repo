# This code produces various figures from the growth, flux, and excess atom fraction results


#Graph output (taxa in same order for all 6 panels within a graph, not colored phylogenetically):
  #difference in WADS:
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_NoPhyla_wad.diff.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$wad.diff.boot.median[inds1])
    x.min <- min(all.comparisons$wad.diff.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$wad.diff.boot.CI.U, na.rm=TRUE)

    wad.diff.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$wad.diff.boot.median[inds][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      points(x=all.comparisons$wad.diff.boot.median[inds][ranks], y=1:130, pch=21, cex=0.6, bg="black")
      arrows(x0=all.comparisons$wad.diff.boot.CI.L[inds][ranks], y0=1:130, x1=all.comparisons$wad.diff.boot.CI.U[inds][ranks], y1=1:130, length=0, angle=90, code=3)
      pts.with.message <- c(1:130)[all.comparisons$message[inds][ranks] != "none"]
      arrows(x0=all.comparisons$wad.diff.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.01), y0=pts.with.message, x1=all.comparisons$wad.diff.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.1), y1=pts.with.message, length=0.06, angle=30, code=1, col="red")
      abline(v=0, col="red")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("Difference in weighted average density (g mL"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    wad.diff.add.panel(comparisonID=1)
    wad.diff.add.panel(comparisonID=2)
    wad.diff.add.panel(comparisonID=3)
    wad.diff.add.panel(comparisonID=5)
    wad.diff.add.panel(comparisonID=6)
    wad.diff.add.panel(comparisonID=7)
    rm(wad.diff.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #excess atom fraction (atom percent excess, expressed as a fraction rather than as a percentage):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_NoPhyla_ape.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$ape.boot.median[inds1])
    x.min <- min(all.comparisons$ape.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$ape.boot.CI.U, na.rm=TRUE)

    ape.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$ape.boot.median[inds][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      points(x=all.comparisons$ape.boot.median[inds][ranks], y=1:130, pch=21, cex=0.6, bg="black")
      arrows(x0=all.comparisons$ape.boot.CI.L[inds][ranks], y0=1:130, x1=all.comparisons$ape.boot.CI.U[inds][ranks], y1=1:130, length=0, angle=90, code=3)
      pts.with.message <- c(1:130)[all.comparisons$message[inds][ranks] != "none"]
      arrows(x0=all.comparisons$ape.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.01), y0=pts.with.message, x1=all.comparisons$ape.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.1), y1=pts.with.message, length=0.06, angle=30, code=1, col="red")
      abline(v=0, col="red")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext("Excess atom fraction", side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    ape.add.panel(comparisonID=1)
    ape.add.panel(comparisonID=2)
    ape.add.panel(comparisonID=3)
    ape.add.panel(comparisonID=5)
    ape.add.panel(comparisonID=6)
    ape.add.panel(comparisonID=7)
    rm(ape.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #intrinsic rate of increase (r):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_NoPhyla_r.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$r.boot.median[inds1])
    # x.min <- min(all.comparisons$r.boot.CI.L, na.rm=TRUE)
    # x.max <- max(all.comparisons$r.boot.CI.U, na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5

    r.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$r.boot.median[inds][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      points(x=all.comparisons$r.boot.median[inds][ranks], y=1:130, pch=21, cex=0.6, bg="black")
      arrows(x0=all.comparisons$r.boot.CI.L[inds][ranks], y0=1:130, x1=all.comparisons$r.boot.CI.U[inds][ranks], y1=1:130, length=0, angle=90, code=3)
      pts.with.message <- c(1:130)[all.comparisons$message[inds][ranks] != "none"]
      arrows(x0=all.comparisons$r.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.01), y0=pts.with.message, x1=all.comparisons$r.boot.CI.U[inds][ranks][pts.with.message]+((x.max-x.min)*0.1), y1=pts.with.message, length=0.06, angle=30, code=1, col="red")
      abline(v=0, col="red")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    r.add.panel(comparisonID=1)
    r.add.panel(comparisonID=2)
    r.add.panel(comparisonID=3)
    r.add.panel(comparisonID=5)
    r.add.panel(comparisonID=6)
    r.add.panel(comparisonID=7)
    rm(r.add.panel)
    par(mfrow=c(1,1))
    
    dev.off()


  #flux of carbon into biomass (convert picograms C per g soil per day to nanograms C per g soil per day):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_NoPhyla_f.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$f.boot.median[inds1]/1000)
    # x.min <- min(all.comparisons$f.boot.CI.L/1000, na.rm=TRUE)
    # x.max <- max(all.comparisons$f.boot.CI.U/1000, na.rm=TRUE)
    x.min <- -5
    x.max <- 50

    f.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(y=1:130, x=all.comparisons$f.boot.median[inds][ranks]/1000, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      points(x=all.comparisons$f.boot.median[inds][ranks]/1000, y=1:130, pch=21, cex=0.6, bg="black")
      arrows(x0=all.comparisons$f.boot.CI.L[inds][ranks]/1000, y0=1:130, x1=all.comparisons$f.boot.CI.U[inds][ranks]/1000, y1=1:130, length=0, angle=90, code=3)
      pts.with.message <- c(1:130)[all.comparisons$message[inds][ranks] != "none"]
      arrows(x0=(all.comparisons$f.boot.CI.U[inds][ranks][pts.with.message]/1000)+((x.max-x.min)*0.01), y0=pts.with.message, x1=(all.comparisons$f.boot.CI.U[inds][ranks][pts.with.message]/1000)+((x.max-x.min)*0.1), y1=pts.with.message, length=0.06, angle=30, code=1, col="red")
      abline(v=0, col="red")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    f.add.panel(comparisonID=1)
    f.add.panel(comparisonID=2)
    f.add.panel(comparisonID=3)
    f.add.panel(comparisonID=5)
    f.add.panel(comparisonID=6)
    f.add.panel(comparisonID=7)
    rm(f.add.panel)
    par(mfrow=c(1,1))
    
    dev.off()


  #For week 1: plot primed-glucose growth rates (r determined by 13C; units=day-1) vs. primed growth rates (r determined by 18O; units=day-1)
    dev.off()
    # dev.new(width=6, height=6)
    pdf(file="qSIP_output/Figures/GlucGrowth_v_Growth_NoPhyla_Week1.pdf", width=6, height=6)
    par(mai=c(0.9, 0.9, 0.4, 0.4))
    inds2 <- all.comparisons$comparisonID == 2            #growth with priming
    ranks <- order(all.comparisons$r.boot.median[inds1])
    inds3 <- all.comparisons$comparisonID == 3            #growth on glucose with priming
    # x.min <- min(c(all.comparisons$r.boot.CI.L[inds2], all.comparisons$r.boot.CI.L[inds3]), na.rm=TRUE)
    # x.max <- max(c(all.comparisons$r.boot.CI.U[inds2], all.comparisons$r.boot.CI.U[inds3]), na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5
    plot(all.comparisons$r.boot.median[inds3][ranks]~all.comparisons$r.boot.median[inds2][ranks], type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xlim=c(x.min, x.max), ylim=c(x.min, x.max), main="Week 1")
    #plot(y=c(0,x.max), x=c(0,x.max), type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xaxs="i", yaxs="i", main="Week 1")
    abline(h=0, col="red")
    abline(v=0, col="red")
    abline(a=0, b=1, lty=2, col="blue")
    points(x=all.comparisons$r.boot.median[inds2][ranks], y=all.comparisons$r.boot.median[inds3][ranks], pch=21, cex=0.6, bg="black")
    arrows(x0=all.comparisons$r.boot.CI.L[inds2][ranks], y0=all.comparisons$r.boot.median[inds3][ranks], x1=all.comparisons$r.boot.CI.U[inds2][ranks], y1=all.comparisons$r.boot.median[inds3][ranks], length=0, angle=90, code=3)
    arrows(x0=all.comparisons$r.boot.median[inds2][ranks], y0=all.comparisons$r.boot.CI.L[inds3][ranks], x1=all.comparisons$r.boot.median[inds2][ranks], y1=all.comparisons$r.boot.CI.U[inds3][ranks], length=0, angle=90, code=3)

    dev.off()


  #For week 6: plot primed-glucose growth rates (r determined by 13C; units=day-1) vs. primed growth rates (r determined by 18O; units=day-1)
    dev.off()
    # dev.new(width=6, height=6)
    pdf(file="qSIP_output/Figures/GlucGrowth_v_Growth_NoPhyla_Week6.pdf", width=6, height=6)
    par(mai=c(0.9, 0.9, 0.4, 0.4))
    inds6 <- all.comparisons$comparisonID == 6            #growth with priming
    ranks <- order(all.comparisons$r.boot.median[inds1])
    inds7 <- all.comparisons$comparisonID == 7            #growth on glucose with priming
    # x.min <- min(c(all.comparisons$r.boot.CI.L[inds6], all.comparisons$r.boot.CI.L[inds7]), na.rm=TRUE)
    # x.max <- max(c(all.comparisons$r.boot.CI.U[inds6], all.comparisons$r.boot.CI.U[inds7]), na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5
    plot(all.comparisons$r.boot.median[inds7][ranks]~all.comparisons$r.boot.median[inds6][ranks], type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xlim=c(x.min, x.max), ylim=c(x.min, x.max), main="Week 6")
    #plot(y=c(0,x.max), x=c(0,x.max), type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xaxs="i", yaxs="i", main="Week 1")
    abline(h=0, col="red")
    abline(v=0, col="red")
    abline(a=0, b=1, lty=2, col="blue")
    points(x=all.comparisons$r.boot.median[inds6][ranks], y=all.comparisons$r.boot.median[inds7][ranks], pch=21, cex=0.6, bg="black")
    arrows(x0=all.comparisons$r.boot.CI.L[inds6][ranks], y0=all.comparisons$r.boot.median[inds7][ranks], x1=all.comparisons$r.boot.CI.U[inds6][ranks], y1=all.comparisons$r.boot.median[inds7][ranks], length=0, angle=90, code=3)
    arrows(x0=all.comparisons$r.boot.median[inds6][ranks], y0=all.comparisons$r.boot.CI.L[inds7][ranks], x1=all.comparisons$r.boot.median[inds6][ranks], y1=all.comparisons$r.boot.CI.U[inds7][ranks], length=0, angle=90, code=3)

    dev.off()




#Graph output (taxa in same order for all 6 panels within a graph, colored by phylum):
  #difference in WADS:
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_Phyla_wad.diff.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$wad.diff.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    x.min <- min(all.comparisons$wad.diff.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$wad.diff.boot.CI.U, na.rm=TRUE)

    wad.diff.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$wad.diff.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$wad.diff.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$wad.diff.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$wad.diff.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("Difference in weighted average density (g mL"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    wad.diff.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    wad.diff.add.panel(comparisonID=2)
    wad.diff.add.panel(comparisonID=3)
    wad.diff.add.panel(comparisonID=5)
    wad.diff.add.panel(comparisonID=6)
    wad.diff.add.panel(comparisonID=7)
    rm(wad.diff.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #excess atom fraction (atom percent excess, expressed as a fraction rather than as a percentage):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_Phyla_ape.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$ape.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    x.min <- min(all.comparisons$ape.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$ape.boot.CI.U, na.rm=TRUE)

    ape.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$ape.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$ape.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$ape.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$ape.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext("Excess atom fraction", side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    ape.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    ape.add.panel(comparisonID=2)
    ape.add.panel(comparisonID=3)
    ape.add.panel(comparisonID=5)
    ape.add.panel(comparisonID=6)
    ape.add.panel(comparisonID=7)
    rm(ape.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #intrinsic rate of increase (r):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_Phyla_r.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    # x.min <- min(all.comparisons$r.boot.CI.L, na.rm=TRUE)
    # x.max <- max(all.comparisons$r.boot.CI.U, na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5

    r.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$r.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$r.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$r.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$r.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    r.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    r.add.panel(comparisonID=2)
    r.add.panel(comparisonID=3)
    r.add.panel(comparisonID=5)
    r.add.panel(comparisonID=6)
    r.add.panel(comparisonID=7)
    rm(r.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #flux of carbon into biomass (convert picograms C per g soil per day to nanograms C per g soil per day):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_Phyla_f.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$f.boot.median[inds1]/1000)
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    # x.min <- min(all.comparisons$f.boot.CI.L/1000, na.rm=TRUE)
    # x.max <- max(all.comparisons$f.boot.CI.U/1000, na.rm=TRUE)
    x.min <- -5
    x.max <- 50

    f.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(y=1:130, x=all.comparisons$f.boot.median[inds][tax.order$ranks]/1000, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$f.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$f.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$f.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    f.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    f.add.panel(comparisonID=2)
    f.add.panel(comparisonID=3)
    f.add.panel(comparisonID=5)
    f.add.panel(comparisonID=6)
    f.add.panel(comparisonID=7)
    rm(f.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #For week 1: plot primed-glucose growth rates (r determined by 13C; units=day-1) vs. primed growth rates (r determined by 18O; units=day-1)
    dev.off()
    # dev.new(width=6, height=6)
    pdf(file="qSIP_output/Figures/GlucGrowth_v_Growth_Phyla_Week1.pdf", width=6, height=6)
    par(mai=c(0.9, 0.9, 0.4, 0.4))
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds2 <- all.comparisons$comparisonID == 2            #growth with priming
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    inds3 <- all.comparisons$comparisonID == 3            #growth on glucose with priming
    # x.min <- min(c(all.comparisons$r.boot.CI.L[inds2], all.comparisons$r.boot.CI.L[inds3]), na.rm=TRUE)
    # x.max <- max(c(all.comparisons$r.boot.CI.U[inds2], all.comparisons$r.boot.CI.U[inds3]), na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5
    plot(all.comparisons$r.boot.median[inds3][ranks]~all.comparisons$r.boot.median[inds2][ranks], type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xlim=c(x.min, x.max), ylim=c(x.min, x.max), main="Week 1")
    #plot(y=c(0,x.max), x=c(0,x.max), type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xaxs="i", yaxs="i", main="Week 1")
    abline(h=0, col="red")
    abline(v=0, col="red")
    abline(a=0, b=1, lty=2, col="blue")
    legend(x=0, y=1.05*x.max, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    for (p in 1:length(phyla)){
      comparison.x <- all.comparisons[inds2,]
      comp.ranked.x <- comparison.x[tax.order$ranks,]
      mids.x <- comp.ranked.x$r.boot.median[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      lowers.x <- comp.ranked.x$r.boot.CI.L[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      uppers.x <- comp.ranked.x$r.boot.CI.U[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      comparison.y <- all.comparisons[inds3,]
      comp.ranked.y <- comparison.y[tax.order$ranks,]
      mids.y <- comp.ranked.y$r.boot.median[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      lowers.y <- comp.ranked.y$r.boot.CI.L[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      uppers.y <- comp.ranked.y$r.boot.CI.U[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      points(x=mids.x, y=mids.y, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    dev.off()


  #For week 6: plot primed-glucose growth rates (r determined by 13C; units=day-1) vs. primed growth rates (r determined by 18O; units=day-1)
    dev.off()
    # dev.new(width=6, height=6)
    pdf(file="qSIP_output/Figures/GlucGrowth_v_Growth_Phyla_Week6.pdf", width=6, height=6)
    par(mai=c(0.9, 0.9, 0.4, 0.4))
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds6 <- all.comparisons$comparisonID == 6            #growth with priming
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    inds7 <- all.comparisons$comparisonID == 7            #growth on glucose with priming
    # x.min <- min(c(all.comparisons$r.boot.CI.L[inds6], all.comparisons$r.boot.CI.L[inds7]), na.rm=TRUE)
    # x.max <- max(c(all.comparisons$r.boot.CI.U[inds6], all.comparisons$r.boot.CI.U[inds7]), na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5
    plot(all.comparisons$r.boot.median[inds7][ranks]~all.comparisons$r.boot.median[inds6][ranks], type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xlim=c(x.min, x.max), ylim=c(x.min, x.max), main="Week 6")
    #plot(y=c(0,x.max), x=c(0,x.max), type="n", bty="l", xlab=expression(paste("Growth rate (r) with priming (day"^-1, ")", sep="")), ylab=expression(paste("Growth rate (r) on glucose with priming (day"^-1, ")", sep="")), xaxs="i", yaxs="i", main="Week 6")
    abline(h=0, col="red")
    abline(v=0, col="red")
    abline(a=0, b=1, lty=2, col="blue")
    legend(x=0, y=1.05*x.max, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    for (p in 1:length(phyla)){
      comparison.x <- all.comparisons[inds6,]
      comp.ranked.x <- comparison.x[tax.order$ranks,]
      mids.x <- comp.ranked.x$r.boot.median[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      lowers.x <- comp.ranked.x$r.boot.CI.L[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      uppers.x <- comp.ranked.x$r.boot.CI.U[as.character(comp.ranked.x$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      comparison.y <- all.comparisons[inds7,]
      comp.ranked.y <- comparison.y[tax.order$ranks,]
      mids.y <- comp.ranked.y$r.boot.median[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      lowers.y <- comp.ranked.y$r.boot.CI.L[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      uppers.y <- comp.ranked.y$r.boot.CI.U[as.character(comp.ranked.y$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
      points(x=mids.x, y=mids.y, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    dev.off()




#Graph output (taxa re-sorted highest to lowest in each of the 6 panels within a graph, colored by phylum):
  #difference in WADS:
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_resorted_Phyla_wad.diff.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    x.min <- min(all.comparisons$wad.diff.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$wad.diff.boot.CI.U, na.rm=TRUE)

    wad.diff.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      ranks <- order(all.comparisons$wad.diff.boot.median[inds])
      tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
      plot(1:130~all.comparisons$wad.diff.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$wad.diff.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$wad.diff.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$wad.diff.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("Difference in weighted average density (g mL"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    wad.diff.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    wad.diff.add.panel(comparisonID=2)
    wad.diff.add.panel(comparisonID=3)
    wad.diff.add.panel(comparisonID=5)
    wad.diff.add.panel(comparisonID=6)
    wad.diff.add.panel(comparisonID=7)
    rm(wad.diff.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #excess atom fraction (atom percent excess, expressed as a fraction rather than as a percentage):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_resorted_Phyla_ape.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    x.min <- min(all.comparisons$ape.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$ape.boot.CI.U, na.rm=TRUE)

    ape.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      ranks <- order(all.comparisons$ape.boot.median[inds])
      tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
      plot(1:130~all.comparisons$ape.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$ape.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$ape.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$ape.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext("Excess atom fraction", side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    ape.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    ape.add.panel(comparisonID=2)
    ape.add.panel(comparisonID=3)
    ape.add.panel(comparisonID=5)
    ape.add.panel(comparisonID=6)
    ape.add.panel(comparisonID=7)
    rm(ape.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #intrinsic rate of increase (r):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_resorted_Phyla_r.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    # x.min <- min(all.comparisons$r.boot.CI.L, na.rm=TRUE)
    # x.max <- max(all.comparisons$r.boot.CI.U, na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5

    r.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      ranks <- order(all.comparisons$r.boot.median[inds])
      tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
      plot(1:130~all.comparisons$r.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$r.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$r.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$r.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    r.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    r.add.panel(comparisonID=2)
    r.add.panel(comparisonID=3)
    r.add.panel(comparisonID=5)
    r.add.panel(comparisonID=6)
    r.add.panel(comparisonID=7)
    rm(r.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #flux of carbon into biomass (convert picograms C per g soil per day to nanograms C per g soil per day):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_resorted_Phyla_f.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    # x.min <- min(all.comparisons$f.boot.CI.L/1000, na.rm=TRUE)
    # x.max <- max(all.comparisons$f.boot.CI.U/1000, na.rm=TRUE)
    x.min <- -5
    x.max <- 50

    f.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      ranks <- order(all.comparisons$f.boot.median[inds]/1000)
      tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
      plot(y=1:130, x=all.comparisons$f.boot.median[inds][tax.order$ranks]/1000, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$f.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$f.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$f.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    f.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    f.add.panel(comparisonID=2)
    f.add.panel(comparisonID=3)
    f.add.panel(comparisonID=5)
    f.add.panel(comparisonID=6)
    f.add.panel(comparisonID=7)
    rm(f.add.panel)
    par(mfrow=c(1,1))

    dev.off()




#Graph output (taxa sorted the same way (and grouped by phylum) in all 6 panels within a graph, colored by phylum):
  #difference in WADS:
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_PhylumGroups_wad.diff.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$wad.diff.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    x.min <- min(all.comparisons$wad.diff.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$wad.diff.boot.CI.U, na.rm=TRUE)

    wad.diff.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$wad.diff.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      counter <- 1
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        mids <- curr.comp.ranked$wad.diff.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$wad.diff.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$wad.diff.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        tax.nums <- counter:(counter+length(mids)-1)
        counter <- counter+length(mids)
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("Difference in weighted average density (g mL"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    wad.diff.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    wad.diff.add.panel(comparisonID=2)
    wad.diff.add.panel(comparisonID=3)
    wad.diff.add.panel(comparisonID=5)
    wad.diff.add.panel(comparisonID=6)
    wad.diff.add.panel(comparisonID=7)
    rm(wad.diff.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #excess atom fraction (atom percent excess, expressed as a fraction rather than as a percentage):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_PhylumGroups_ape.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$ape.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    x.min <- min(all.comparisons$ape.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$ape.boot.CI.U, na.rm=TRUE)

    ape.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$ape.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      counter <- 1
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        mids <- curr.comp.ranked$ape.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$ape.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$ape.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        tax.nums <- counter:(counter+length(mids)-1)
        counter <- counter+length(mids)
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext("Excess atom fraction", side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    ape.add.panel(comparisonID=1)
    legend(x=1.2*x.min, y=1.05*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    ape.add.panel(comparisonID=2)
    ape.add.panel(comparisonID=3)
    ape.add.panel(comparisonID=5)
    ape.add.panel(comparisonID=6)
    ape.add.panel(comparisonID=7)
    rm(ape.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #intrinsic rate of increase (r):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_PhylumGroups_r.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    # x.min <- min(all.comparisons$r.boot.CI.L, na.rm=TRUE)
    # x.max <- max(all.comparisons$r.boot.CI.U, na.rm=TRUE)
    x.min <- -1
    x.max <- 1.5

    r.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(1:130~all.comparisons$r.boot.median[inds][tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      counter <- 1
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        mids <- curr.comp.ranked$r.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$r.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$r.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        tax.nums <- counter:(counter+length(mids)-1)
        counter <- counter+length(mids)
        points(x=mids, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    r.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    r.add.panel(comparisonID=2)
    r.add.panel(comparisonID=3)
    r.add.panel(comparisonID=5)
    r.add.panel(comparisonID=6)
    r.add.panel(comparisonID=7)
    rm(r.add.panel)
    par(mfrow=c(1,1))

    dev.off()


  #flux of carbon into biomass (convert picograms C per g soil per day to nanograms C per g soil per day):
    dev.off()
    # dev.new(width=10, height=7.5)
    pdf(file="qSIP_output/Figures/Taxa_same_order_PhylumGroups_f.pdf", width=10, height=7.5)
    par(mfrow=c(2,3))
    par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    ranks <- order(all.comparisons$f.boot.median[inds1]/1000)
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    # x.min <- min(all.comparisons$f.boot.CI.L/1000, na.rm=TRUE)
    # x.max <- max(all.comparisons$f.boot.CI.U/1000, na.rm=TRUE)
    x.min <- -5
    x.max <- 50

    f.add.panel <- function(comparisonID){
      inds <- all.comparisons$comparisonID == comparisonID
      plot(y=1:130, x=all.comparisons$f.boot.median[inds][tax.order$ranks]/1000, type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      mtext(paste(all.comparisons$trt.code.1[inds][1], "v", all.comparisons$trt.code.2[inds][1], sep=" "), side=3, line=-0.1, cex=0.75)
      counter <- 1
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        mids <- curr.comp.ranked$f.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$f.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$f.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        tax.nums <- counter:(counter+length(mids)-1)
        counter <- counter+length(mids)
        points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      abline(v=0, col="black")
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
      mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
      par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
      axis(side=2, at=1:130, labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
      mtext("Taxon", side=2, line=1.35, cex=0.75)
    }

    f.add.panel(comparisonID=1)
    legend(x=0.5*x.max, y=0.6*130, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    f.add.panel(comparisonID=2)
    f.add.panel(comparisonID=3)
    f.add.panel(comparisonID=5)
    f.add.panel(comparisonID=6)
    f.add.panel(comparisonID=7)
    rm(f.add.panel)
    par(mfrow=c(1,1))

    dev.off()




#Calculate & plot the fraction of the growth rate with priming (r determined by 18O) attributable to glucose (r determined by 13C):
  #Week 1:
    dev.off()
    pdf(file="qSIP_output/Figures/FractionGrowthFromGlucose_Week1.pdf", width=6, height=6)
    inds2 <- all.comparisons$comparisonID == 2  #with priming
    inds3 <- all.comparisons$comparisonID == 3  #on glucose with priming
    plot(y=(all.comparisons$r.boot.median[inds3] / all.comparisons$r.boot.median[inds2]), x=1:130, bty="l", type="p", pch=21, bg="black", xlab="Taxon", ylab="r on glucose with priming / r with priming", main="Week 1")
    dev.off()
  #Week 6:
    dev.off()
    pdf(file="qSIP_output/Figures/FractionGrowthFromGlucose_Week6.pdf", width=6, height=6)
    inds6 <- all.comparisons$comparisonID == 6  #with priming
    inds7 <- all.comparisons$comparisonID == 7  #on glucose with priming
    plot(y=(all.comparisons$r.boot.median[inds7] / all.comparisons$r.boot.median[inds6]), x=1:130, bty="l", type="p", pch=21, bg="black", xlab="Taxon", ylab="r on glucose with priming / r with priming", main="Week 6")
    dev.off()

  #Weeks 1 & 6 plotted on same scale:
    dev.off()
    # dev.new(width=12, height=6)
    pdf(file="qSIP_output/Figures/FractionGrowthFromGlucose_Week1+6.pdf", width=12, height=6)
    par(mfrow=c(1,2))
    inds2 <- all.comparisons$comparisonID == 2  #with priming; Week 1
    inds3 <- all.comparisons$comparisonID == 3  #on glucose with priming; Week 1
    inds6 <- all.comparisons$comparisonID == 6  #with priming; Week 6
    inds7 <- all.comparisons$comparisonID == 7  #on glucose with priming; Week 6
    y.min <- min(c((all.comparisons$r.boot.median[inds3] / all.comparisons$r.boot.median[inds2]), (all.comparisons$r.boot.median[inds7] / all.comparisons$r.boot.median[inds6])), na.rm=TRUE)
    y.max <- max(c((all.comparisons$r.boot.median[inds3] / all.comparisons$r.boot.median[inds2]), (all.comparisons$r.boot.median[inds7] / all.comparisons$r.boot.median[inds6])), na.rm=TRUE)
    plot(y=(all.comparisons$r.boot.median[inds3] / all.comparisons$r.boot.median[inds2]), x=1:130, bty="l", type="p", pch=21, bg="black", ylim=c(y.min, y.max), xlab="Taxon", ylab="r on glucose with priming / r with priming", main="Week 1")
    plot(y=(all.comparisons$r.boot.median[inds7] / all.comparisons$r.boot.median[inds6]), x=1:130, bty="l", type="p", pch=21, bg="black", ylim=c(y.min, y.max), xlab="Taxon", ylab="r on glucose with priming / r with priming", main="Week 6")

    dev.off()
