# This code performs various calculations & analyses that examine how well the functions are working


#Compare 18O growth results to the case where prop.O.from.water=0.50:
  set.seed(100)
  all.comparisons.5 <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, M.soil=Sdat, vars=c("taxon", "density.g.ml", "copies", "tube", "trt.code", "g.soil"), prop.O.from.water=0.50, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1)
  
  all.comparisons.3 <- all.comparisons
  #Get only the 18O comparisons:
  comparisons.18O.3 <- all.comparisons.3[all.comparisons.3$comparisonID %in% c(1,2,5,6),]
  comparisons.18O.5 <- all.comparisons.5[all.comparisons.5$comparisonID %in% c(1,2,5,6),]

  min(c(comparisons.18O.3$r.boot.median, comparisons.18O.5$r.boot.median), na.rm=TRUE)
  max(c(comparisons.18O.3$r.boot.median, comparisons.18O.5$r.boot.median), na.rm=TRUE)
  min(c(comparisons.18O.3$r.boot.CI.L, comparisons.18O.5$r.boot.CI.L), na.rm=TRUE)
  max(c(comparisons.18O.3$r.boot.CI.U, comparisons.18O.5$r.boot.CI.U), na.rm=TRUE)
  
  pdf(file="qSIP_output/Figures/ProportionOxygenFromWater_33_vs_50.pdf", width=6, height=6)
  par(mai=c(1.02, 1.02, 0.82, 0.42))
  plot(x=comparisons.18O.5$r.boot.median, y=comparisons.18O.3$r.boot.median, bty="l", type="p", pch=21, bg="black", xlim=c(-0.02, 0.34), ylim=c(-0.02, 0.34), xlab=expression(paste("r (day"^-1, ") using 0.50", sep="")), ylab=expression(paste("r (day"^-1, ") using 0.33", sep="")), main="18O growth rates (median of bootstrap estimates)")
  # plot(x=comparisons.18O.5$r.boot.median, y=comparisons.18O.3$r.boot.median, bty="l", type="p", pch=21, bg="black", xlim=c(-0.08, 1.1), ylim=c(-0.08, 1.1), xlab=expression(paste("r (day"^-1, ") using 0.50", sep="")), ylab=expression(paste("r (day"^-1, ") using 0.33", sep="")), main="18O growth rates (median & CI of bootstrap estimates)")
  # arrows(x0=comparisons.18O.5$r.boot.CI.L, y0=comparisons.18O.3$r.boot.median, x1=comparisons.18O.5$r.boot.CI.U, y1=comparisons.18O.3$r.boot.median, length=0, angle=90, code=3, col="black")
  # arrows(x0=comparisons.18O.5$r.boot.median, y0=comparisons.18O.3$r.boot.CI.L, x1=comparisons.18O.5$r.boot.median, y1=comparisons.18O.3$r.boot.CI.U, length=0, angle=90, code=3, col="black")
  abline(a=0, b=1, col="red")
  dev.off()


  #Comparing GC content calculated with the density-GC equations from McHugh and Schildkraut
    pdf(file="qSIP_output/Figures/GC_McHugh_vs_Schildkraut.pdf", width=6, height=6)
    par(mfrow=c(2,1))
    hist(GC.taxa.McHugh$GC, xlim=c(0,1), ylim=c(0,50), xlab="GC content", main="McHugh")
    hist(GC.taxa.Schildkraut$GC, xlim=c(0,1), ylim=c(0,50), xlab="GC content", main="Schildkraut")
    par(mfrow=c(1,1))
    dev.off()
