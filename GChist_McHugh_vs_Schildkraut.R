#Comparing GC content calculated with the density-GC equations from McHugh and Schildkraut
  pdf(file="qSIP_output/Figures/GC_McHugh_vs_Schildkraut.pdf", width=6, height=6)
  par(mfrow=c(2,1))
  hist(GC.taxa.McHugh$GC, xlim=c(0,1), ylim=c(0,50), xlab="GC content", main="McHugh")
  hist(GC.taxa.Schildkraut$GC, xlim=c(0,1), ylim=c(0,50), xlab="GC content", main="Schildkraut")
  par(mfrow=c(1,1))
  dev.off()
