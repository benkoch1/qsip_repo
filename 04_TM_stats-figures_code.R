# This code produces figures and performs relevant statistical tests for the TM qSIP data


graphics.off()	#close all graphics windows


#Set working directory:
  #ALREADY DONE FOR THIS WORKSPACE IN PREVIOUSLY RUN CODE; only reset it here if loading previously saved workspace (see below)


#Reload the saved workspace resulting from the previous script:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  load("qSIP_workspaces/TM_01-02-03/.RData")


#Load libraries & scripts:
  #(none to load here)






#THIS BLOCK NO LONGER NEEDED; USE 'all.growth.abund.exp' OR 'all.growth.abund.lin' INSTEAD OR BETTER TO USE REAL RATES OUTPUT FROM ALL.TAXA.CALCS & ALL.TAXA.CALCS.POP:
#Get the observed total copies per gram of soil at time t for each taxon:______________________________________________________________________________________
  #{
    #Create a vector of the taxon-specific sensitivity file names to use in plotting:
      all.sens.files <-list.files("qSIP_output/Sensitivity")
      sens.files <- sort(all.sens.files[(length(levels(data.melted$taxon))+1):length(all.sens.files)])
    #Create a data frame containing the number of total copies per gram of soil at Time t (observed) for all taxa:
      all.abund.tT <- data.frame(matrix(NA, nrow=length(levels(data.melted$taxon)), ncol=2))
      names(all.abund.tT) <- c("taxon", "tot.copies.g.soil.tT.obs")
      for (i in 1:length(levels(data.melted$taxon))){
        curr.U.sens <- read.table(paste("qSIP_output/Sensitivity/", sens.files[i], sep=""), header=TRUE, sep="\t", colClasses="numeric")
        curr.taxon <- gsub(pattern=".+\\_(\\d+)\\.txt", replacement="\\1", x=sens.files[i], perl=TRUE)   #get the ID (name) of the current taxon
        all.abund.tT$taxon[i] <- as.numeric(curr.taxon)
        all.abund.tT$tot.copies.g.soil.tT.obs[i] <- unique(curr.U.sens$tot.copies.g.soil.tT.obs)
      }
      summary(all.abund.tT)
  #}


#MOVE TO FIGURES CODE & REWORK BASED ON REAL RATES OUTPUT FROM ALL.TAXA.CALCS & ALL.TAXA.CALCS.POP:
#Plot rates vs. number of copies/g.soil for all 3 rates (r.net, b, d) at both levels of abundance (T0 & Tt):___________________________________________________
  #{
    #Verify that taxa are in same order in each data.frame:
      summary(U.sens.all.taxa)
      summary(all.rates)
      sum(all.rates$taxonID != U.sens.all.taxa$taxon)
      sum(as.numeric(as.character(all.rates$taxonID)) != all.abund.tT$taxon)
      sum(as.numeric(as.character(U.sens.all.taxa$taxon)) != all.abund.tT$taxon)
    #Create the plots (with all rates on arithmetic axis):
      par(mfrow=c(2,3))
      plot(y=all.rates$d.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="d.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$d.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$b.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="b.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$b.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$r.net.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      abline(lm(all.rates$r.net.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
      plot(y=all.rates$d.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="d.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      plot(y=all.rates$b.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="b.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      plot(y=all.rates$r.net.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
      par(mfrow=c(1,1))
    #Look at regressions:
      # d vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$d.boot.median
        summary(lm(Y.temp~X.temp))
      # b vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$b.boot.median
        summary(lm(Y.temp~X.temp))
      # r.net vs copies.T0:
        X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
        Y.temp <- all.rates$r.net.boot.median
        summary(lm(Y.temp~X.temp))
      # d vs copies.Tt:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$d.boot.median
        summary(lm(Y.temp~X.temp))
      # b vs copies.T0:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$b.boot.median
        summary(lm(Y.temp~X.temp))
      # r.net vs copies.T0:
        X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
        Y.temp <- all.rates$r.net.boot.median
        summary(lm(Y.temp~X.temp))

      #Create the plots (with all b & d rates on log10 axis):
        par(mfrow=c(2,3))
        plot(y=log10(-all.rates$d.boot.median), x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(abs(d.boot.median)) (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)")
        abline(lm(log10(-all.rates$d.boot.median)~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
        plot(y=log10(all.rates$b.boot.median), x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(b.boot.median) (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)")
        plot(y=all.rates$r.net.boot.median, x=log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.T0.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
        abline(lm(all.rates$r.net.boot.median~log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)), col="red", lwd=3)
        plot(y=log10(-all.rates$d.boot.median), x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(abs(d.boot.median)) (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)")
        plot(y=log10(all.rates$b.boot.median), x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="log10(b.boot.median) (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)")
        abline(lm(log10(all.rates$b.boot.median)~log10(all.abund.tT$tot.copies.g.soil.tT.obs)), col="red", lwd=3)
        plot(y=all.rates$r.net.boot.median, x=log10(all.abund.tT$tot.copies.g.soil.tT.obs), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(tot.copies.Tt.obs) (copies g soil-1)", ylim=c(-0.5, 0.5))
        par(mfrow=c(1,1))
      #Look at regressions:
        # d vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- log10(-all.rates$d.boot.median)
          summary(lm(Y.temp~X.temp))
        # b vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- log10(all.rates$b.boot.median)
          summary(lm(Y.temp~X.temp))
        # r.net vs copies.T0:
          X.temp <- log10(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
          Y.temp <- all.rates$r.net.boot.median
          summary(lm(Y.temp~X.temp))
        # d vs copies.Tt:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- log10(-all.rates$d.boot.median)
          summary(lm(Y.temp~X.temp))
        # b vs copies.T0:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- log10(all.rates$b.boot.median)
          summary(lm(Y.temp~X.temp))
        # r.net vs copies.T0:
          X.temp <- log10(all.abund.tT$tot.copies.g.soil.tT.obs)
          Y.temp <- all.rates$r.net.boot.median
          summary(lm(Y.temp~X.temp))

      #Look at the relationship between birth rate and net growth rate:
        plot(y=all.rates$r.net.boot.median, x=log10(all.rates$b.boot.median), bty="l", type="p", pch=21, col="black", bg="black", ylab="r.net.boot.median (day-1)", xlab="log10(b.boot.median) (day-1)")
        abline(lm(all.rates$r.net.boot.median~log10(all.rates$b.boot.median)), col="red", lwd=3)
        summary(lm(all.rates$r.net.boot.median~log10(all.rates$b.boot.median)))
    
        graphics.off()
  #}


#MOVE TO FIGURES CODE & UPDATE AS NECESSARY:
#Estimate assemblage-level turnover rates and compare to literature values using radiolabeled nucleotides/amino acids:_________________________________________
  #{
    #Calculate assemblage-level turnover using death rates (convert death rates to positive values) and initial abundances:
      graphics.off()
      assemblage.turnover.d <- sum(-all.rates$d.boot.median*U.sens.all.taxa$tot.copies.g.soil.t0.obs) / sum(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
      assemblage.turnover.d
    #Calculate assemblage-level turnover using birth rates and initial abundances:
      assemblage.turnover.b <- sum(all.rates$b.boot.median*U.sens.all.taxa$tot.copies.g.soil.t0.obs) / sum(U.sens.all.taxa$tot.copies.g.soil.t0.obs)
      assemblage.turnover.b
    #Import literature values for bacterial assemblage-level turnover from Rousk & Baath 2011 (Table 1):
      Lit.turnover <- read.table("qSIP_data/Lit_turnover_for_R.txt", header=TRUE, sep="\t")
      summary(Lit.turnover)
    #Graph literature turnover values to compare with those from these data (rough graph):
      x.values.lit <- (1:dim(Lit.turnover)[1])-1
      plot(y=Lit.turnover$mean.turnover.rate.days, x=x.values.lit, bty="l", type="p", pch=21, col="black", bg="black", xlim=c(0,100), ylim=c(0,max(Lit.turnover[,4:6], na.rm=TRUE)))
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3)
      points(x=15, y=assemblage.turnover.d, pch=21, col="black", bg="red")    #death rate is more reflective of true turnover than is birth rate
      points(x=15, y=assemblage.turnover.b, pch=21, col="black", bg="green")
  #}


#MOVE TO FIGURES CODE & UPDATE AS NECESSARY:
#Graph the literature bacterial assemblage turnover rates in comparison to those estimated here - formatted for powerpoint):___________________________________
  #{
    #Turnover rates - in units of day-1:
      graphics.off()
      # dev.new(width=3.5, height=5)
      pdf(file="qSIP_output/Figures/TM_assemblage_turnover_comparison_slide.pdf", width=3.5, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      y.mins <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.maxs <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.min <- min(y.mins[y.mins != -Inf], na.rm=TRUE)
      y.max <- max(y.maxs[y.maxs != Inf], na.rm=TRUE)
      x.values.lit <- (1:dim(Lit.turnover)[1])-1

      plot(y=c(1,1), x=c(0,15), type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min, y.max), main="")
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3, col="black", lwd=1.5)
      points(x=x.values.lit, y=Lit.turnover$mean.turnover.rate.days, pch=21, cex=1.5, col="black", bg="black")
      points(x=13.5, y=assemblage.turnover.d, pch=21, cex=1.5, col="black", bg="red")    #death rate is more reflective of true turnover than is birth rate

      par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
      axis(side=1, at=0:15, labels=NA, tck=0, las=1, cex.axis=1.0)
      mtext("Literature values", side=1, line=1.4, at=5.5, cex=1.6)
      par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
      axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
      mtext(expression(paste("Assemblage turnover rate (day"^-1, ")", sep="")), side=2, line=2.6, cex=1.6)

      dev.off()
  #}


#MOVE TO FIGURES CODE & UPDATE AS NECESSARY:
#Graph the literature bacterial assemblage turnover rates only - formatted for powerpoint):____________________________________________________________________
  #{
    #Turnover rates - in units of day-1:
      graphics.off()
      # dev.new(width=3.5, height=5)
      pdf(file="qSIP_output/Figures/TM_assemblage_turnover_literature_only_slide.pdf", width=3.5, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      y.mins <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.maxs <- c(0, as.numeric(unlist(Lit.turnover[,4:6])), assemblage.turnover.d, assemblage.turnover.b)
      y.min <- min(y.mins[y.mins != -Inf], na.rm=TRUE)
      y.max <- max(y.maxs[y.maxs != Inf], na.rm=TRUE)
      x.values.lit <- (1:dim(Lit.turnover)[1])-1

      plot(y=c(1,1), x=c(0,15), type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min, y.max), main="")
      arrows(x0=x.values.lit, y0=Lit.turnover$min.turnover.rate.days, x1=x.values.lit, y1=Lit.turnover$max.turnover.rate.days, length=0, angle=90, code=3, col="black", lwd=1.5)
      points(x=x.values.lit, y=Lit.turnover$mean.turnover.rate.days, pch=21, cex=1.5, col="black", bg="black")

      par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
      axis(side=1, at=0:15, labels=NA, tck=0, las=1, cex.axis=1.0)
      mtext("Literature values", side=1, line=1.4, at=5.5, cex=1.6)
      par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
      axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
      mtext(expression(paste("Assemblage turnover rate (day"^-1, ")", sep="")), side=2, line=2.6, cex=1.6)

      dev.off()
  #}






#Graph the bootstrapped birth, death, and net growth and flux rates:___________________________________________________________________________________________
  #{
    #Growth & C flux rates - in units of r and C flux:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_growth&flux.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.boot.CI.L, all.rates$f.death.boot.CI.L)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.boot.CI.U, all.rates$f.death.boot.CI.U)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000
  
      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.b, y0=tax.nums, x1=uppers.b, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.d, y0=tax.nums, x1=uppers.d, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }
  
      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:dim(DATA)[1], x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.gross <- curr.comp.ranked$f.gross.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.gross <- curr.comp.ranked$f.gross.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=lowers.gross/1000, y0=tax.nums, x1=uppers.gross/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=mids.gross/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.death <- curr.comp.ranked$f.death.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.death <- curr.comp.ranked$f.death.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=lowers.death/1000, y0=tax.nums, x1=uppers.death/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=mids.death/1000, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=x.max.f, y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:dim(DATA)[1], x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100000), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100000, x.max.f+100000)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100000), y0=tax.nums, x1=log10((uppers/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.gross <- curr.comp.ranked$f.gross.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.gross <- curr.comp.ranked$f.gross.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.gross/1000)+100000), y0=tax.nums, x1=log10((uppers.gross/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.gross/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers.death <- curr.comp.ranked$f.death.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers.death <- curr.comp.ranked$f.death.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            arrows(x0=log10((lowers.death/1000)+100000), y0=tax.nums, x1=log10((uppers.death/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
            points(x=log10((mids.death/1000)+100000), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100000), y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100000)-((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04), log10(x.max.f+100000)+((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,20000,30000,40000,50000,60000,70000,80000,90000,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100000]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*dim(all.rates)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the observed birth, death, and (bootstrapped) net growth and flux rates:________________________________________________________________________________
  #{
    #Growth & C flux rates - in units of r and C flux:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_same_order_PhylumGroups_growth&flux_observed.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.obs, all.rates$d.obs)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.obs, all.rates$d.obs)
      x.mins.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.L, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.maxs.f <- c(all.rates$f.net.boot.median, all.rates$f.net.boot.CI.U, all.rates$f.gross.obs, all.rates$f.death.obs)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)
      x.min.f <- min(x.mins.f[x.mins.f != -Inf], na.rm=TRUE)/1000
      x.max.f <- max(x.maxs.f[x.maxs.f != Inf], na.rm=TRUE)/1000

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      f.add.panel <- function(DATA, log=FALSE){
        if (log == FALSE){
          plot(y=1:dim(DATA)[1], x=DATA$f.net.boot.median[tax.order$ranks]/1000, type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.f, x.max.f), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=mids/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=lowers/1000, y0=tax.nums, x1=uppers/1000, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=mids.gross/1000, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=mids.death/1000, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=x.max.f, y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(x.min.f-((x.max.f-x.min.f)*0.04), x.max.f+((x.max.f-x.min.f)*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
        if (log == TRUE){
          x.min.f <- min(x.mins.f[x.mins.f != -Inf & x.mins.f > x.min.f*1000], na.rm=TRUE)/1000   #reset the minimum to the second-smallest number          
          plot(y=1:dim(DATA)[1], x=log10((DATA$f.net.boot.median[tax.order$ranks]/1000)+100000), type="n", bty="n", xlab="", ylab="", xaxt="n", yaxt="n", xlim=log10(c(x.min.f+100000, x.max.f+100000)), main="")
          counter <- 1
          for (p in 1:length(phyla)){
            curr.comp.ranked <- DATA[tax.order$ranks,]
            mids <- curr.comp.ranked$f.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            lowers <- curr.comp.ranked$f.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            uppers <- curr.comp.ranked$f.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            tax.nums <- counter:(counter+length(mids)-1)
            counter <- counter+length(mids)
            points(x=log10((mids/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
            arrows(x0=log10((lowers/1000)+100000), y0=tax.nums, x1=log10((uppers/1000)+100000), y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
            mids.gross <- curr.comp.ranked$f.gross.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.gross/1000)+100000), y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
            mids.death <- curr.comp.ranked$f.death.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
            points(x=log10((mids.death/1000)+100000), y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
          }
          legend(x=log10(x.max.f+100000), y=dim(DATA)[1], legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=1, yjust=1)
          # abline(v=0, col="black")
          par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
          axis(side=1, at=c(log10(x.min.f+100000)-((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04), log10(x.max.f+100000)+((log10(x.max.f+100000)-log10(x.min.f+100000))*0.04)), labels=FALSE, tck=0, las=1, cex.axis=0.6)
          AT <- c(10,20,30,40,50,60,70,80,90,100,200,300,400,500,600,700,800,900,1000,2000,3000,4000,5000,6000,7000,8000,9000,10000,20000,30000,40000,50000,60000,70000,80000,90000,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000)
          axis(side=1, at=log10(AT), labels=AT, tck=-0.015, las=1, cex.axis=0.6)
          mtext(expression(paste("C flux into biomass (ng C g soil"^-1, " day"^-1, ")  [log"[10], " + 100000]", sep="")), side=1, line=1.4, cex=0.75)
          par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
          # axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
          # mtext("Taxon", side=2, line=1.35, cex=0.75)
        }
      }

      r.add.panel(DATA=all.rates)
      # legend(x=0.5*x.max.r, y=0.6*dim(all.rates)[1], legend=phyla, bty="n", text.col=as.character(phyla.cols), cex=0.6)
      f.add.panel(DATA=all.rates, log=FALSE)
      rm(r.add.panel)
      rm(f.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates (no flux panel):____________________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.b, y0=tax.nums, x1=uppers.b, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=lowers.d, y0=tax.nums, x1=uppers.d, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=1.04*x.min.r, y=1.04*(dim(DATA)[1]-1), legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=0, yjust=1, xpd=NA)
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the observed birth, death, and (bootstrapped) net growth rates (no flux panel):_________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=7.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_observed.pdf", width=7.5, height=7.5)
      par(mfcol=c(1,2))
      par(mai=c(0.44,0.42,0.2,0.05), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      x.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.obs, all.rates$d.obs)
      x.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.obs, all.rates$d.obs)
      x.min.r <- min(x.mins.r[x.mins.r != -Inf], na.rm=TRUE)
      x.max.r <- max(x.maxs.r[x.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=1:dim(DATA)[1], x=DATA$r.net.boot.median[tax.order$ranks], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", xlim=c(x.min.r, x.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=mids.net, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=lowers.net, y0=tax.nums, x1=uppers.net, y1=tax.nums, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(5,6,9,10,16,17,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=-1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(5,10,20))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(16))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,17))){
            text(x=x.max.r, y=mean(tax.nums), labels=phyla[p], adj=c(0,0.5), pos=4, offset=3, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.b, y=tax.nums, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.obs[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          points(x=mids.d, y=tax.nums, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=1.04*x.min.r, y=1.04*(dim(DATA)[1]-1), legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[12]), as.character(phyla.cols[12]), "gray30"), pt.bg=c(as.character(phyla.cols[12]), "white", as.character(phyla.cols[12])), bty="o", cex=0.6, xjust=0, yjust=1, xpd=NA)
        abline(v=0, col="black")
        par(mgp=c(3,0,0))				  #set spacing for the x-axis labels (the second value)
        axis(side=1, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=1, line=1.4, cex=0.75)
        par(mgp=c(3,0.45,0))			#set spacing for the y-axis labels (the second value)
        axis(side=2, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=2, line=1.35, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only (horizontal layout):___________________________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=4)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_horizontal.pdf", width=7.5, height=4)
      par(mai=c(0.29,0.47,0.60,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          points(x=tax.nums, y=mids.net, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=as.character(phyla.cols[p]))
          par(xpd=NA)
          if(!is.element(p, c(3,5,6,8,9,10,11,13,14,16,17,18,21,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(3,5,8,13,21))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,9,14,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(10,16))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(11,17))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=0.5, cex=0.6, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(18))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=3.0, cex=0.6, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=tax.nums, y=mids.b, pch=21, cex=0.6, col=as.character(phyla.cols[p]), bg="white")
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=0.5)
          points(x=tax.nums, y=mids.d, pch=21, cex=0.6, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=1-(0.02*(dim(DATA)[1]-1)), y=y.min.r, legend=c("net", "gross", "death"), pch=21, col=c(as.character(phyla.cols[2]), as.character(phyla.cols[2]), "gray30"), pt.bg=c(as.character(phyla.cols[2]), "white", as.character(phyla.cols[2])), bty="o", cex=0.6, xjust=0, yjust=0, xpd=NA)
        abline(h=0, col="black")
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Taxon", side=1, line=0.4, cex=0.75)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=1.7, at=0, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only (horizontal layout - formatted for powerpoint):________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=6)
      pdf(file="qSIP_output/Figures/TM_Taxa_PhylumGroups_growth_horizontal_slide.pdf", width=10, height=6)
      par(mai=c(0.49,0.80,1.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla <- levels(data.melted$phylum)
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        counter <- 1
        for (p in 1:length(phyla)){
          curr.comp.ranked <- DATA[tax.order$ranks,]
          mids.net <- curr.comp.ranked$r.net.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.net <- curr.comp.ranked$r.net.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.net <- curr.comp.ranked$r.net.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          tax.nums <- counter:(counter+length(mids.net)-1)
          counter <- counter+length(mids.net)
          par(xpd=NA)
          if(!is.element(p, c(2,3,5,6,7,8,10,11,12,13,14,16,17,18,21,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.10, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(3,7,13,22))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=2.90, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(2,5,11,14))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.30, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(21))){
            text(x=mean(tax.nums)-5, y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=1.30, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(8,16))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=3.70, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(6,12,17))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=0.50, cex=1.1, col=as.character(phyla.cols)[p])
          }
          else if (is.element(p, c(10,18))){
            text(x=mean(tax.nums), y=y.max.r, labels=phyla[p], adj=c(0,0.5), pos=3, offset=4.50, cex=1.1, col=as.character(phyla.cols)[p])
          }
          par(xpd=FALSE)
          mids.b <- curr.comp.ranked$b.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.b <- curr.comp.ranked$b.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.b <- curr.comp.ranked$b.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          mids.d <- curr.comp.ranked$d.boot.median[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          lowers.d <- curr.comp.ranked$d.boot.CI.L[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]
          uppers.d <- curr.comp.ranked$d.boot.CI.U[as.character(curr.comp.ranked$taxonID) %in% as.character(taxa.id$taxon[taxa.id$phylum == phyla[p]])]

          arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=as.character(phyla.cols[p]), lwd=1.5)
          points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col=as.character(phyla.cols[p]), bg="white")
          points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col=as.character(phyla.cols[p]), bg=as.character(phyla.cols[p]))
          points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="gray30", bg=as.character(phyla.cols[p]))
        }
        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net growth", "reproduction", "death"), pch=21, col=c(as.character(phyla.cols[19]), as.character(phyla.cols[19]), "gray30"), pt.bg=c(as.character(phyla.cols[19]), "white", as.character(phyla.cols[19])), bty="o", pt.cex=1.5, cex=1.0, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col="black", lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only, without phyla (horizontal layout):____________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=7.5, height=3.5)
      pdf(file="qSIP_output/Figures/TM_Taxa_growth_horizontal.pdf", width=7.5, height=3.5)
      par(mai=c(0.29,0.47,0.10,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        points(x=tax.nums, y=mids.net, pch=21, cex=0.6, col=phyla.cols[7], bg=phyla.cols[7])
        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7])
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=0.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=0.6, col="black", bg="white")
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U
        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="black", lwd=0.5)
        points(x=tax.nums, y=mids.d, pch=21, cex=0.6, col="black", bg="black")
        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net", "gross", "death"), pch=21, col=c(phyla.cols[7], "black", "black"), pt.bg=c(phyla.cols[7], "white", "black"), bty="o", cex=0.6, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col="red", lty=2)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.015, las=1, cex.axis=0.6)
        mtext("Ranked taxon", side=1, line=0.4, cex=0.75)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.015, las=1, cex.axis=0.6)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=1.7, at=0, cex=0.75)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth, death, and net growth rates only, without phyla (horizontal layout - formatted for powerpoint):_________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_growth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=1.5)
        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="red", lwd=1.5)
        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7], lwd=1.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col="black", bg="white")
        points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col="black", bg=phyla.cols[7])
        points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="black", bg="red")

        legend(x=dim(DATA)[1]+(0.02*(dim(DATA)[1]-1)), y=y.max.r+(0.02*(y.max.r-y.min.r)), legend=c("net growth", "reproduction", "death"), pch=21, col=c("black", "black", "black"), pt.bg=c(phyla.cols[7], "white", "red"), bty="o", pt.cex=1.5, cex=1.0, xjust=1, yjust=1, xpd=NA)
        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped birth rates only, without phyla (horizontal layout - formatted for powerpoint):________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_birth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$b.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.b, x1=tax.nums, y1=uppers.b, length=0, angle=90, code=3, col="black", lwd=1.5)
        points(x=tax.nums, y=mids.b, pch=21, cex=1.5, col="black", bg="white")

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("reproduction (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped death rates only, without phyla (horizontal layout - formatted for powerpoint):________________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_death_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$d.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.d, x1=tax.nums, y1=uppers.d, length=0, angle=90, code=3, col="red", lwd=1.5)
        points(x=tax.nums, y=mids.d, pch=21, cex=1.5, col="black", bg="red")

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("mortality (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Graph the bootstrapped net growth rates only, without phyla (horizontal layout - formatted for powerpoint):___________________________________________________
  #{
    #Growth rates - in units of r:
      graphics.off()
      # dev.new(width=10, height=5)
      pdf(file="qSIP_output/Figures/TM_Taxa_net_growth_horizontal_slide.pdf", width=10, height=5)
      par(mai=c(0.49,0.80,0.03,0.03), cex=1, mex=0.75)				#set the margins (bottom, left, top, right) in inches
      phyla.cols <- cols.for.phyla$col
      ranks <- order(all.rates$r.net.boot.median, decreasing=TRUE)
      tax.order <- data.frame(axis.loc=seq(1, dim(all.rates)[1]), ranks)
      y.mins.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.L, all.rates$b.boot.CI.L, all.rates$d.boot.CI.L)
      y.maxs.r <- c(all.rates$r.net.boot.median, all.rates$r.net.boot.CI.U, all.rates$b.boot.CI.U, all.rates$d.boot.CI.U)
      y.min.r <- min(y.mins.r[y.mins.r != -Inf], na.rm=TRUE)
      y.max.r <- max(y.maxs.r[y.maxs.r != Inf], na.rm=TRUE)

      r.add.panel <- function(DATA){
        plot(y=DATA$r.net.boot.median[tax.order$ranks], x=1:dim(DATA)[1], type="n", bty="l", xlab="", ylab="", xaxt="n", yaxt="n", ylim=c(y.min.r, y.max.r), main="")
        curr.comp.ranked <- DATA[tax.order$ranks,]
        mids.net <- curr.comp.ranked$r.net.boot.median
        lowers.net <- curr.comp.ranked$r.net.boot.CI.L
        uppers.net <- curr.comp.ranked$r.net.boot.CI.U
        tax.nums <- 1:length(mids.net)
        mids.b <- curr.comp.ranked$b.boot.median
        lowers.b <- curr.comp.ranked$b.boot.CI.L
        uppers.b <- curr.comp.ranked$b.boot.CI.U
        mids.d <- curr.comp.ranked$d.boot.median
        lowers.d <- curr.comp.ranked$d.boot.CI.L
        uppers.d <- curr.comp.ranked$d.boot.CI.U

        arrows(x0=tax.nums, y0=lowers.net, x1=tax.nums, y1=uppers.net, length=0, angle=90, code=3, col=phyla.cols[7], lwd=1.5)
        points(x=tax.nums, y=mids.net, pch=21, cex=1.5, col="black", bg=phyla.cols[7])

        abline(h=0, col=as.character(phyla.cols[2]), lty=1, lwd=1.5)
        par(mgp=c(3,0,0))			#set spacing for the x-axis labels (the second value)
        axis(side=1, at=1:dim(DATA)[1], labels=rep(NA, 103), tck=-0.010, las=1, cex.axis=1.0)
        mtext("Ranked taxon", side=1, line=1.4, cex=1.6)
        par(mgp=c(3,0.45,0))				  #set spacing for the y-axis labels (the second value)
        axis(side=2, tck=-0.010, las=1, cex.axis=1.0)
        mtext(expression(paste("r (day"^-1, ")", sep="")), side=2, line=2.6, at=0, cex=1.6)
      }

      r.add.panel(DATA=all.rates)
      rm(r.add.panel)
      par(mfrow=c(1,1))

      dev.off()
  #}


#Examine the distributions of birth, death, and net growth rates:______________________________________________________________________________________________
  #{
    #Histograms:
      par(mfrow=c(2,2))
      hist(all.rates$r.net.obs)
      hist(all.rates$r.net.boot.median)
      hist(all.rates$b.boot.median)
      hist(all.rates$d.boot.median)
      par(mfrow=c(1,1))
    #Histograms with log transformations:
      par(mfrow=c(2,2))
      hist(all.rates$r.net.obs)
      hist(all.rates$r.net.boot.median)
      hist(log10(all.rates$b.boot.median))    #excludes any negative birth rates
      hist(log10(-all.rates$d.boot.median))   #multiply death rates by -1 before taking the log
      par(mfrow=c(1,1))
    #K-S tests:
      ks.test(x=all.rates$r.net.obs, y=pnorm)
      ks.test(x=all.rates$r.net.boot.median, y=pnorm)
      ks.test(x=all.rates$b.boot.median, y=plnorm)
      ks.test(x=all.rates$d.boot.median, y=pnorm)
      ks.test(x=all.rates$d.boot.median, y=plnorm)
  #}




#Save workspace:
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/TM_01-02-03-04/.RData", envir=.GlobalEnv)



