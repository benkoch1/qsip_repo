# This code performs additional analyses and creates additional graphs for the BH_qSIP dataset


#_1_Create a refined plot containing both wad.diff and ape:
  #first, determine the empirical relationship between wad.diff and ape for 13C and 18O comparisons:
    plot(y=all.comparisons$wad.diff.obs, x=all.comparisons$ape.obs) #includes both 18O and 13C comparisons
      #18O-only data points:
      plot(y=all.comparisons$wad.diff.obs[all.comparisons$comparisonID %in% c(1,2,5,6)], x=all.comparisons$ape.obs[all.comparisons$comparisonID %in% c(1,2,5,6)]) #only 18O comparisons
      ape.obs.18O <- all.comparisons$ape.obs[all.comparisons$comparisonID %in% c(1,2,5,6)]
      wad.diff.obs.18O <- all.comparisons$wad.diff.obs[all.comparisons$comparisonID %in% c(1,2,5,6)]
      summary(lm(wad.diff.obs.18O~ape.obs.18O))
      coef(lm(wad.diff.obs.18O~ape.obs.18O))
      #13C-only data points:
      plot(y=all.comparisons$wad.diff.obs[all.comparisons$comparisonID %in% c(3,7)], x=all.comparisons$ape.obs[all.comparisons$comparisonID %in% c(3,7)]) #only 13C comparisons
      ape.obs.13C <- all.comparisons$ape.obs[all.comparisons$comparisonID %in% c(3,7)]
      wad.diff.obs.13C <- all.comparisons$wad.diff.obs[all.comparisons$comparisonID %in% c(3,7)]
      summary(lm(wad.diff.obs.13C~ape.obs.13C))
      coef(lm(wad.diff.obs.13C~ape.obs.13C))

  #plot difference in WADS & APE on same graph with two axes:
    dev.off()
    dimensions <- c((18.3/2.54), (13.725/2.54))
    dev.new(width=dimensions[1], height=dimensions[2])
    # pdf(file="qSIP_output/Figures/_Pretty_waddiff&ape.pdf", width=dimensions[1], height=dimensions[2])
    layout(mat=matrix(c(1,2,3,4,5,6), 2, 3, byrow=TRUE), widths=c(1/3,1/3,1/3), heights=c(1/2,1/2))
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    x.min <- min(all.comparisons$wad.diff.boot.CI.L, na.rm=TRUE)
    x.max <- max(all.comparisons$wad.diff.boot.CI.U, na.rm=TRUE)
    AT.ape.18O <- format(seq(-0.4, 0.6, 0.2), digits=1)
    AT.18O <- (as.numeric(AT.ape.18O)*coef(lm(wad.diff.obs.18O~ape.obs.18O))[2])+coef(lm(wad.diff.obs.18O~ape.obs.18O))[1]
    AT.ape.13C <- format(seq(-0.4, 0.6, 0.2), digits=1)
    AT.13C <- (as.numeric(AT.ape.13C)*coef(lm(wad.diff.obs.13C~ape.obs.13C))[2])+coef(lm(wad.diff.obs.13C~ape.obs.13C))[1]

    wad.diff.add.panel <- function(comparisonID, AT.iso, y.axis){
      inds <- all.comparisons$comparisonID == comparisonID
      ranks <- order(all.comparisons$wad.diff.boot.median[inds])
      tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
      plot(1:130~all.comparisons$wad.diff.boot.median[inds][tax.order$ranks], type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), main="")
      for (p in 1:length(phyla)){
        current.comparison <- all.comparisons[inds,]
        curr.comp.ranked <- current.comparison[tax.order$ranks,]
        tax.nums <- tax.order$axis.loc[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        mids <- curr.comp.ranked$wad.diff.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        lowers <- curr.comp.ranked$wad.diff.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        uppers <- curr.comp.ranked$wad.diff.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
        points(x=mids, y=tax.nums, pch=21, cex=0.4, col=phyla.cols[p], bg=phyla.cols[p])
        arrows(x0=lowers, y0=tax.nums, x1=uppers, y1=tax.nums, length=0, angle=90, code=3, col=phyla.cols[p])
      }
      axis(side=1, at=c(x.min, x.max)*1000, labels=FALSE, tck=0)
      axis(side=3, at=c(x.min, x.max)*1000, labels=FALSE, tck=0)
      abline(v=0, col="black", lty=2)
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=1, labels=FALSE, tck=-0.015, las=1, cex.axis=0.6)
      par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
      axis(side=3, at=AT.iso, labels=FALSE, tck=-0.015, las=1, cex.axis=0.6)
      if (y.axis == TRUE){
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=c(-1000, 1000), labels=FALSE, tck=0)
      }
    }

    par(mai=c(0.1,0.25,0.44,0.05), cex=1, mex=0.75)
    wad.diff.add.panel(comparisonID=1, AT.iso=AT.18O, y.axis=TRUE)
    par(mgp=c(3,0.25,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=3, at=AT.18O, labels=AT.ape.18O, tck=-0.015, las=1, cex.axis=0.6)
    par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, at=1:130, labels=rep(NA, 130), tck=-0.015, las=1, cex.axis=0.6)
    mtext("Ranked taxon", side=2, line=0.45, cex=0.75)
    text(x=x.min*1.03, y=130*1.01, labels="Week 1", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="control", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^18, "O", sep="")), adj=c(0,1), cex=0.6)
    par(xpd=NA)
    legend(x=0.033, y=0.88*130, xjust=0.5, yjust=1, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
    par(xpd=FALSE)
    par(mai=c(0.1,0.25,0.44,0.05), cex=1, mex=0.75)
    wad.diff.add.panel(comparisonID=2, AT.iso=AT.18O, y.axis=FALSE)
    par(mgp=c(3,0.25,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=3, at=AT.18O, labels=AT.ape.18O, tck=-0.015, las=1, cex.axis=0.6)
    text(x=x.min*1.03, y=130*1.01, labels="Week 1", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="added carbon", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^18, "O", sep="")), adj=c(0,1), cex=0.6)
    par(mai=c(0.1,0.25,0.44,0.05), cex=1, mex=0.75)
    mtext(expression(paste("Excess atom fraction ("^18, "O or "^13, "C)", sep="")), side=3, line=1.3, cex=0.75)
    wad.diff.add.panel(comparisonID=3, AT.iso=AT.13C, y.axis=FALSE)
    par(mgp=c(3,0.25,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=3, at=AT.13C, labels=AT.ape.13C, tck=-0.015, las=1, cex.axis=0.6)
    text(x=x.min*1.03, y=130*1.01, labels="Week 1", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="added carbon", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^13, "C", sep="")), adj=c(0,1), cex=0.6)
    par(mai=c(0.44,0.25,0.1,0.05), cex=1, mex=0.75)
    wad.diff.add.panel(comparisonID=5, AT.iso=AT.18O, y.axis=TRUE)
    par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, at=1:130, labels=rep(NA, 130), tck=-0.015, las=1, cex.axis=0.6)
    mtext("Ranked taxon", side=2, line=0.45, cex=0.75)
    text(x=x.min*1.03, y=130*1.01, labels="Week 6", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="control", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^18, "O", sep="")), adj=c(0,1), cex=0.6)
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    par(mai=c(0.44,0.25,0.1,0.05), cex=1, mex=0.75)
    wad.diff.add.panel(comparisonID=6, AT.iso=AT.18O, y.axis=FALSE)
    text(x=x.min*1.03, y=130*1.01, labels="Week 6", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="added carbon", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^18, "O", sep="")), adj=c(0,1), cex=0.6)
    mtext(expression(paste("Difference in weighted average density (g mL"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    par(mai=c(0.44,0.25,0.1,0.05), cex=1, mex=0.75)
    wad.diff.add.panel(comparisonID=7, AT.iso=AT.13C, y.axis=FALSE)
    text(x=x.min*1.03, y=130*1.01, labels="Week 6", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.95, labels="added carbon", adj=c(0,1), cex=0.6)
    text(x=x.min*1.03, y=130*0.89, labels=expression(paste(""^13, "C", sep="")), adj=c(0,1), cex=0.6)
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    rm(wad.diff.add.panel)
    par(mfrow=c(1,1))

    dev.off()


#_2a_Create a refined plot of primed-glucose growth rates (r determined by 13C; units=day-1) vs. primed growth rates (r determined by 18O; units=day-1)
  #Plot 2 panels: week 1 & week 6 - SQUARE AXES
    dev.off()
    dimensions <- c((8.9/2.54), (17.8/2.54))
    dev.new(width=dimensions[1], height=dimensions[2])
    # pdf(file="qSIP_output/Figures/_Pretty_GlucGrowth_v_Growth_Square.pdf", width=dimensions[1], height=dimensions[2])
    layout(mat=matrix(c(1,2), 2, 1), heights=c(1/2,1/2))
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    inds2 <- all.comparisons$comparisonID == 2            #growth with priming (week 1)
    inds3 <- all.comparisons$comparisonID == 3            #growth on glucose with priming (week 1)
    inds6 <- all.comparisons$comparisonID == 6            #growth with priming (week 6)
    inds7 <- all.comparisons$comparisonID == 7            #growth on glucose with priming (week 6)
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    min(c(all.comparisons$r.boot.CI.L[inds2], all.comparisons$r.boot.CI.L[inds3], all.comparisons$r.boot.CI.L[inds6], all.comparisons$r.boot.CI.L[inds7]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.CI.U[inds2], all.comparisons$r.boot.CI.U[inds3], all.comparisons$r.boot.CI.U[inds6], all.comparisons$r.boot.CI.U[inds7]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.median[inds2], all.comparisons$r.boot.median[inds6]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.median[inds3], all.comparisons$r.boot.median[inds7]), na.rm=TRUE)
    x.min <- 0
    x.max <- 0.33
    y.min <- 0
    y.max <- 0.33
    
    #Week 1:
    par(mai=c(0.44,0.54,0.2,0.05), cex=1, mex=0.75)
    plot(all.comparisons$r.boot.median[inds3][ranks]~all.comparisons$r.boot.median[inds2][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), ylim=c(y.min, y.max), main="")
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    par(mgp=c(3,0.5,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth on added carbon (day"^-1, ")", sep="")), side=2, line=2.1, cex=0.75)
    mtext("Week 1", side=3, line=-0.1, cex=0.75)
    abline(a=0, b=1, lty=2)
    legend(x=-0.02, y=1.05*y.max, xjust=0, yjust=1, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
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
      points(x=mids.x, y=mids.y, pch=21, cex=0.4, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    #Week 6:
    par(mai=c(0.44,0.54,0.2,0.05), cex=1, mex=0.75)
    plot(all.comparisons$r.boot.median[inds7][ranks]~all.comparisons$r.boot.median[inds6][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), ylim=c(y.min, y.max), main="")
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth in the presence of added carbon (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
    par(mgp=c(3,0.5,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth on added carbon (day"^-1, ")", sep="")), side=2, line=2.1, cex=0.75)
    mtext("Week 6", side=3, line=-0.1, cex=0.75)
    abline(a=0, b=1, lty=2)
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
      points(x=mids.x, y=mids.y, pch=21, cex=0.4, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    dev.off()


  #Plot 2 panels: week 1 & week 6 - SQUASHED AXES
    dev.off()
    dimensions <- c((8.9/2.54), (17.8/2.54))
    dev.new(width=dimensions[1], height=dimensions[2])
    # pdf(file="qSIP_output/Figures/_Pretty_GlucGrowth_v_Growth_Squashed.pdf", width=dimensions[1], height=dimensions[2])
    layout(mat=matrix(c(1,2), 2, 1), heights=c(1/2,1/2))
    phyla <- levels(data.melted$phylum)
    phyla.cols <- rainbow(length(phyla))
    inds1 <- all.comparisons$comparisonID == 1
    inds2 <- all.comparisons$comparisonID == 2            #growth with priming (week 1)
    inds3 <- all.comparisons$comparisonID == 3            #growth on glucose with priming (week 1)
    inds6 <- all.comparisons$comparisonID == 6            #growth with priming (week 6)
    inds7 <- all.comparisons$comparisonID == 7            #growth on glucose with priming (week 6)
    ranks <- order(all.comparisons$r.boot.median[inds1])
    tax.order <- data.frame(axis.loc=seq(1, 130), ranks)
    min(c(all.comparisons$r.boot.CI.L[inds2], all.comparisons$r.boot.CI.L[inds3], all.comparisons$r.boot.CI.L[inds6], all.comparisons$r.boot.CI.L[inds7]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.CI.U[inds2], all.comparisons$r.boot.CI.U[inds3], all.comparisons$r.boot.CI.U[inds6], all.comparisons$r.boot.CI.U[inds7]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.median[inds2], all.comparisons$r.boot.median[inds6]), na.rm=TRUE)
    max(c(all.comparisons$r.boot.median[inds3], all.comparisons$r.boot.median[inds7]), na.rm=TRUE)
    x.min <- 0
    x.max <- 0.33
    y.min <- 0
    y.max <- 0.11
  
    #Week 1:
    par(mai=c(0.44,0.54,0.2,0.05), cex=1, mex=0.75)
    plot(all.comparisons$r.boot.median[inds3][ranks]~all.comparisons$r.boot.median[inds2][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), ylim=c(y.min, y.max), main="")
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    par(mgp=c(3,0.5,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth on added carbon (day"^-1, ")", sep="")), side=2, line=2.1, cex=0.75)
    mtext("Week 1", side=3, line=-0.1, cex=0.75)
    abline(a=0, b=1, lty=2)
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
      points(x=mids.x, y=mids.y, pch=21, cex=0.4, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    #Week 6:
    par(mai=c(0.44,0.54,0.2,0.05), cex=1, mex=0.75)
    plot(all.comparisons$r.boot.median[inds7][ranks]~all.comparisons$r.boot.median[inds6][ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min, x.max), ylim=c(y.min, y.max), main="")
    par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
    axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth in the presence of added carbon (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
    par(mgp=c(3,0.5,0))			#set spacing for the y-axis labels (the second value)
    axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
    mtext(expression(paste("Growth on added carbon (day"^-1, ")", sep="")), side=2, line=2.1, cex=0.75)
    mtext("Week 6", side=3, line=-0.1, cex=0.75)
    abline(a=0, b=1, lty=2)
    legend(x=0.143, y=1.05*y.max, xjust=0, yjust=1, legend=phyla, bty="n", text.col=phyla.cols, cex=0.6)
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
      points(x=mids.x, y=mids.y, pch=21, cex=0.4, col=phyla.cols[p], bg=phyla.cols[p])
      arrows(x0=lowers.x, y0=mids.y, x1=uppers.x, y1=mids.y, length=0, angle=90, code=3, col=phyla.cols[p])
      arrows(x0=mids.x, y0=lowers.y, x1=mids.x, y1=uppers.y, length=0, angle=90, code=3, col=phyla.cols[p])
    }

    dev.off()


#_2b_For those taxa that exhibit growth on glucose, what is the range in the ratio of (growth on glucose/growth in presence of glucose)?
  #Week 1:
    inds2 <- all.comparisons$comparisonID == 2            #growth with priming (week 1)
    inds3 <- all.comparisons$comparisonID == 3            #growth on glucose with priming (week 1)
    ranks <- order(all.comparisons$r.boot.CI.L[inds3])
    w1.growth.on.glucose <- all.comparisons$r.boot.median[inds3][ranks]
    w1.growth.with.glucose <- all.comparisons$r.boot.median[inds2][ranks]
    w1.ratio.for.gluc.growers <- w1.growth.on.glucose[all.comparisons$r.boot.CI.L[inds3][ranks] > 0] / w1.growth.with.glucose[all.comparisons$r.boot.CI.L[inds3][ranks] > 0]
    range(w1.ratio.for.gluc.growers)
    mean(w1.ratio.for.gluc.growers)
    median(w1.ratio.for.gluc.growers)

  #Week 6:
    inds6 <- all.comparisons$comparisonID == 6            #growth with priming (week 6)
    inds7 <- all.comparisons$comparisonID == 7            #growth on glucose with priming (week 6)
    ranks <- order(all.comparisons$r.boot.CI.L[inds7])
    w6.growth.on.glucose <- all.comparisons$r.boot.median[inds7][ranks]
    w6.growth.with.glucose <- all.comparisons$r.boot.median[inds6][ranks]
    w6.ratio.for.gluc.growers <- w6.growth.on.glucose[all.comparisons$r.boot.CI.L[inds7][ranks] > 0] / w6.growth.with.glucose[all.comparisons$r.boot.CI.L[inds7][ranks] > 0]
    range(w6.ratio.for.gluc.growers)
    mean(w6.ratio.for.gluc.growers)
    median(w6.ratio.for.gluc.growers)

    dev.off()
    dev.new(width=6, height=6)
    # pdf(file="qSIP_output/Figures/_Ugly_GlucGrowth_to_Growth_for_GlucGrowers.pdf", width=6, height=6)
    boxplot(list(w1.ratio.for.gluc.growers, w6.ratio.for.gluc.growers), names=c("Week 1", "Week 6"), ylim=c(0,1), ylab="growth on glucose / growth with glucose", main="for only those taxa with positive growth on glucose")

    dev.off()



