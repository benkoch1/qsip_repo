# This code performs various analyses and produces various figures from the growth, flux, and excess atom fraction results


#Reload the saved workspace (only necessary if starting fresh from this script and not from 01_BH_OTU_calcs_code...):
#(Adjust path to most recently saved workspace as neccesary)
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  load("qSIP_workspaces/2015_07_30_01_BH_OTU_calcs_code_piecemeal/.RData")


#_0a_Evaluate how the number of replicates affects the estimate of WAD for the unlabeled treatment:
  #{
  #Subset the data to only those OTUs that occured in all 12 unlabeled (16-O, 12-C) tubes:
    #First, subset the data (that was previously filtered to contain only OTUS that occurred in 34 of 36 tubes) to grab only those taxon-fractions associated with one of the 16O,12C tubes:
      data.melted.unlab <- data.melted[grep(pattern="\\d\\_\\w\\_(?!13C).*16O", data.melted$trt.code, perl=TRUE),]
        #Re-convert the factor columns to factor:
          data.melted.unlab$taxon <- factor(data.melted.unlab$taxon)
          data.melted.unlab$SampleID <- factor(data.melted.unlab$SampleID)
          data.melted.unlab$trt.code <- factor(data.melted.unlab$trt.code)
          data.melted.unlab$tube <- factor(data.melted.unlab$tube)
          data.melted.unlab$kingdom <- factor(data.melted.unlab$kingdom)
          data.melted.unlab$phylum <- factor(data.melted.unlab$phylum)
          data.melted.unlab$class <- factor(data.melted.unlab$class)
          data.melted.unlab$order <- factor(data.melted.unlab$order)
          data.melted.unlab$family <- factor(data.melted.unlab$family)
          data.melted.unlab$genus <- factor(data.melted.unlab$genus)
          data.melted.unlab$species <- factor(data.melted.unlab$species)
      dim(data.melted)
      dim(data.melted.unlab)
      levels(data.melted.unlab$trt.code)

    #Subset the unlabeled data created above to grab only those taxon-fractions with copies present:
      data.melted.unlab.occurrences <- data.melted.unlab[data.melted.unlab$copies > 0,]
        #Re-convert the factor columns to factor:
          data.melted.unlab.occurrences$taxon <- factor(data.melted.unlab.occurrences$taxon)
          data.melted.unlab.occurrences$SampleID <- factor(data.melted.unlab.occurrences$SampleID)
          data.melted.unlab.occurrences$trt.code <- factor(data.melted.unlab.occurrences$trt.code)
          data.melted.unlab.occurrences$tube <- factor(data.melted.unlab.occurrences$tube)
          data.melted.unlab.occurrences$kingdom <- factor(data.melted.unlab.occurrences$kingdom)
          data.melted.unlab.occurrences$phylum <- factor(data.melted.unlab.occurrences$phylum)
          data.melted.unlab.occurrences$class <- factor(data.melted.unlab.occurrences$class)
          data.melted.unlab.occurrences$order <- factor(data.melted.unlab.occurrences$order)
          data.melted.unlab.occurrences$family <- factor(data.melted.unlab.occurrences$family)
          data.melted.unlab.occurrences$genus <- factor(data.melted.unlab.occurrences$genus)
          data.melted.unlab.occurrences$species <- factor(data.melted.unlab.occurrences$species)
      dim(data.melted)
      dim(data.melted.unlab)
      dim(data.melted.unlab.occurrences)

    #Calculate the number of unique unlabeled tubes with copies present for each taxon (OTU):
      unlab.tubes.per.OTU <- tapply(data.melted.unlab.occurrences$tube, data.melted.unlab.occurrences$taxon, length.unique)
      unlab.tubes.per.OTU <- sort(unlab.tubes.per.OTU)

    #Keep only those OTUs that occur in all 12 of the 12 unlabeled tubes of the experiment:
      dev.off()
      dev.new(width=3.5, height=7)
      par(mfrow=c(2,1))
      hist(unlab.tubes.per.OTU, main="")
      abline(v=11.5, col="red")
      plot(x=1:length(unlab.tubes.per.OTU), y=as.numeric(unlab.tubes.per.OTU), xlab="Number of OTUs", ylab="Unlabeled tubes per OTU", type="l")
      abline(h=11.5, col="red")
      par(mfrow=c(1,1))
      # unlab.tubes.per.OTU[as.numeric(unlab.tubes.per.OTU) >= 12]
      length(unlab.tubes.per.OTU[as.numeric(unlab.tubes.per.OTU) >= 12])

      dev.off()

    #Subset the data.melted.unlab dataframe so that it only contains taxon-fractions for OTUs occurring in all 12 of the 12 unlabeled tubes:
      data.melted.unlab <- data.melted.unlab[data.melted.unlab$taxon %in% names(unlab.tubes.per.OTU[as.numeric(unlab.tubes.per.OTU) >= 12]),]
      row.names(data.melted.unlab) <- 1:dim(data.melted.unlab)[1]
        #Re-convert the factor columns to factor:
          data.melted.unlab$taxon <- factor(data.melted.unlab$taxon)
          data.melted.unlab$SampleID <- factor(data.melted.unlab$SampleID)
          data.melted.unlab$trt.code <- factor(data.melted.unlab$trt.code)
          data.melted.unlab$tube <- factor(data.melted.unlab$tube)
          data.melted.unlab$kingdom <- factor(data.melted.unlab$kingdom)
          data.melted.unlab$phylum <- factor(data.melted.unlab$phylum)
          data.melted.unlab$class <- factor(data.melted.unlab$class)
          data.melted.unlab$order <- factor(data.melted.unlab$order)
          data.melted.unlab$family <- factor(data.melted.unlab$family)
          data.melted.unlab$genus <- factor(data.melted.unlab$genus)
          data.melted.unlab$species <- factor(data.melted.unlab$species)
      dim(data.melted.all)
      dim(data.melted)
      dim(data.melted.unlab)

  #Calculate WAD for each OTU by bootstrapping each level of possible replication for all treatment-week combinations:
    #Set the number of unlabeled OTUs for which to do the bootstrapping (i.e., do the first X OTUs of the total number of OTUs):
      length(levels(data.melted.unlab$taxon))
      num.unlab.OTUs <- 2
    #Set the number of bootstrapping iterations:
      draws <- 1000
    #Create an empty data frame for all results:
      unlab.wad.boots <- data.frame(taxon=character(), trt.combo=character(), id=character(), num.reps=numeric(), stringsAsFactors=FALSE)
    #Create a template data frame for each OTU's results:
      levels(data.melted.unlab$trt.code)
      trt.combo.names <- c(levels(data.melted.unlab$trt.code), paste(levels(data.melted.unlab$trt.code)[1:2], collapse=" ; "), paste(levels(data.melted.unlab$trt.code)[3:4], collapse=" ; "), paste(levels(data.melted.unlab$trt.code)[c(1,3)], collapse=" ; "), paste(levels(data.melted.unlab$trt.code)[c(2,4)], collapse=" ; "), paste(levels(data.melted.unlab$trt.code), collapse=" ; "))
      trt.combo.ids <- c("wk1noC", "wk1plusC", "wk6noC", "wk6plusC", "wk1", "wk6", "noC", "plusC", "all")
      trt.combo.max.reps <- c(rep(3, 4), rep(6, 4), 12)
      trt.combo.key <- data.frame(names=trt.combo.names, id=trt.combo.ids, max.reps=trt.combo.max.reps, stringsAsFactors=FALSE)
      trt.combo.key
      unlab.wad.boots.OTU.template <- data.frame(taxon=character(sum(trt.combo.max.reps)), trt.combo=character(sum(trt.combo.max.reps)), id=character(sum(trt.combo.max.reps)), num.reps=numeric(sum(trt.combo.max.reps)), stringsAsFactors=FALSE)
      counter <- 1
      for (i in 1:dim(trt.combo.key)[1]){
        unlab.wad.boots.OTU.template$trt.combo[counter:(counter+trt.combo.key$max.reps[i]-1)] <- rep(trt.combo.key$names[i], trt.combo.key$max.reps[i])
        unlab.wad.boots.OTU.template$id[counter:(counter+trt.combo.key$max.reps[i]-1)] <- rep(trt.combo.key$id[i], trt.combo.key$max.reps[i])
        unlab.wad.boots.OTU.template$num.reps[counter:(counter+trt.combo.key$max.reps[i]-1)] <- 1:trt.combo.key$max.reps[i]
        if (i != dim(trt.combo.key)[1]){
          counter <- min(which(unlab.wad.boots.OTU.template$num.reps == 0))
        }
        else  rm(counter)
      }
    #Fill in the data frame for all results with the (selected) OTUs:
      for (i in 1:num.unlab.OTUs){
        unlab.wad.boots.OTU.to.add <- unlab.wad.boots.OTU.template
        unlab.wad.boots.OTU.to.add$taxon[1:dim(unlab.wad.boots.OTU.template)[1]] <- levels(data.melted.unlab$taxon)[i]
        unlab.wad.boots <- rbind(unlab.wad.boots, unlab.wad.boots.OTU.to.add)
      }
      unlab.wad.boots$taxon <- factor(unlab.wad.boots$taxon)
      unlab.wad.boots$trt.combo <- factor(unlab.wad.boots$trt.combo)
      unlab.wad.boots$id <- factor(unlab.wad.boots$id)
      summary(unlab.wad.boots)
      dim(unlab.wad.boots)
    #Add empty columns to stor results of each bootstrapping iteration:
      empty.boots.only <- data.frame(matrix(NA, dim(unlab.wad.boots)[1], draws))
      names(empty.boots.only) <- paste("wad", 1:draws, sep="")
      unlab.wad.boots <- data.frame(unlab.wad.boots, empty.boots.only)
    #Do the bootstrapping WAD calculations for the different treatment combos and levels of replication for the OTUs:
      set.seed(100)
      for (i in 1:dim(unlab.wad.boots)[1]){
        #Define the treatment codes to use in subsetting the data:
          current.trt.codes <- strsplit(x=as.character(unlab.wad.boots$trt.combo[i]), split="\\s;\\s", perl=TRUE)[[1]]
        #Define the subset of data to pass to boot.WAD.func according to those treatment codes (and the number of reps):
          current.data <- data.melted.unlab[data.melted.unlab$taxon==as.character(unlab.wad.boots$taxon[i]) & data.melted.unlab$trt.code %in% current.trt.codes,]
          current.reps.all <- levels(factor(as.character(current.data$tube)))
          current.reps <- current.reps.all[1:unlab.wad.boots$num.reps[i]]
          current.data <- current.data[current.data$tube %in% current.reps,]
        #Calculate the WAD for the current dataset with bootstrapping:
          current.boot.out <- boot.WAD.func(X=current.data, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
        #Write the bootstrapped WADs to the correct row of the output dataframe:
          unlab.wad.boots[i,5:dim(unlab.wad.boots)[2]] <- current.boot.out$boot.wads
      }


    test <- data.melted.unlab[data.melted.unlab$taxon==623634 & data.melted.unlab$trt.code == "1_C_16O" & data.melted.unlab$tube == 1,]
    test.out <- boot.WAD.func(X=test, vars=c("density.g.ml", "copies", "tube"), CI=0.90, draws=1000)
    test.out
    mean(sample(test.out$obs.wads$wad, 1, replace=TRUE), na.rm=T)



    #Avoiding the problem with sample(x) where length(x)==1:

    #Work-around from May 19, 2015 in cohort.start.end.func:
      #sample with replacement from the replicate measures of abundance and write the mean of that sample:
      #but need to incorporate an if-else statement to avoid the problem of sampling from the vector 1:x in the case of length(x)==1:
      if(length(measured.abundances.on.date)==1){
        N.by.date$N.m2.mean[d] <- measured.abundances.on.date
      }
      else {
        N.by.date$N.m2.mean[d] <- mean(sample(x=measured.abundances.on.date, size=length(measured.abundances.on.date), replace=TRUE))
      }

    #The best solution; create a function to force sample to always treat x as a vector:
      #(see examples on the ?sample page and also here: http://stackoverflow.com/questions/13990125/sampling-in-r-from-vector-of-varying-length)
      sample.vec <- function(x, ...){
        x[sample(length(x), ...)]
      }

    #Testing:
      x <- 1:10
      sample.vec(10, size=1, replace=TRUE)
      sample.vec(10, size=1, replace=FALSE)
      sample.vec(10, size=3, replace=TRUE)
      sample.vec(1:10, size=10, replace=TRUE)
      sample.vec(1:10, size=10, replace=FALSE)
      sample.vec(1:10, size=5, replace=TRUE)
      sample.vec(1:10, size=5, replace=FALSE)
      




    #Fix sample for vectors of length 1 (throughout code!): 
    #(these are the files with sample calls): (maybe others in different branches?)
                # 01_BH_calcs_code.R
                # 01_BH_OTU_calcs_code_piecemeal.R
                # 01_BH_OTU_calcs_code.R
                # 01_MH_ANT_calcs_code.R
                # 01_MH_FW_calcs_code.R
                # 01_TM_calcs_code.R
                # 02_BH_OTU_stats-figures_code.R
                # all.taxa.calcs.pop.R
                # all.taxa.calcs.R
                # boot.pop.R
                # boot.TUBE.func.R
                # boot.TUBE.pop.R
                # boot.WAD.func.R
                # diff.wad.calc.R





    plot(x=c(0, max(unlab.wad.boots$num.reps)), y=c(min(unlab.wad.boots[,5:dim(unlab.wad.boots)[2]]), max(unlab.wad.boots[,5:dim(unlab.wad.boots)[2]])), bty="l", type="n", ylab=expression(paste("Weighted average density (g mL"^-1, ")", sep="")), xlab="Number of replicates", ylim=c(1.65, 1.7))
    arrows(x0=unlab.wad.boots$num.reps[unlab.wad.boots$id == "all" & unlab.wad.boots$taxon == 623634], y0=as.numeric(apply(unlab.wad.boots[unlab.wad.boots$id == "all"  & unlab.wad.boots$taxon == 623634, 5:dim(unlab.wad.boots)[2]], 1, quantile, probs=0.05)), x1=unlab.wad.boots$num.reps[unlab.wad.boots$id == "all" & unlab.wad.boots$taxon == 623634], y1=as.numeric(apply(unlab.wad.boots[unlab.wad.boots$id == "all"  & unlab.wad.boots$taxon == 623634, 5:dim(unlab.wad.boots)[2]], 1, quantile, probs=0.95)), length=0.03, angle=90, code=3, col="black")
    points(x=unlab.wad.boots$num.reps[unlab.wad.boots$id == "all" & unlab.wad.boots$taxon == 623634], y=as.numeric(apply(unlab.wad.boots[unlab.wad.boots$id == "all"  & unlab.wad.boots$taxon == 623634, 5:dim(unlab.wad.boots)[2]], 1, median)), pch=21, col="black", bg="black", cex=1)


    #Get a subset of OTUs that occured in all unlabeled (16-O, 12-C) tubes
    #bootstrap wad for each OTU from 1 to total number of reps using these sets:
      #week1 noC
      #week1 +C
      #week6 noC
      #week6 +C
      #noC (week1 & week6)
      #+C (week1 & week6)
      #week1 (noC & +C)
      #week6 (noC & +C)
      #week1 noC, week1 +C, week6 noC, week6 +C
  
    #that is 9 data frames for median only, each with ncol=nOTUs and nrow=total number of reps for that set
    #or: 1 data frame with X+1000 columns
    #X are ID columns: set (1-9, as above), #reps bootstrapped, OTU
    #(so ~(12+24+12)*numOTUs rows = 48*numOTUs)
  
    #Use boot.WAD.func
  

  
  
  #}
