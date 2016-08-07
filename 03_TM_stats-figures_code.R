# This code analyzes the sensitivity of the U parameter and constrains U for the TM qSIP data


graphics.off()	#close all graphics windows


#Set working directory:
  #ALREADY DONE FOR THIS WORKSPACE IN PREVIOUSLY RUN CODE; only reset it here if loading previously saved workspace (see below)


#Reload the saved workspace resulting from the previous script:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  load("qSIP_workspaces/TM_01-02/.RData")


#Load libraries & scripts:
  #(none to load here)


#Import colors for phyla for use below:
  cols.for.phyla <- read.table("qSIP_data/TM_PhylaColors.txt", header=T, sep="\t", comment.char="")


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
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/TM_01-02-03/.RData", envir=.GlobalEnv)
