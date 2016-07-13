### Given two data frames of paired replicates, calculate weighted average density (WAD) and bootstrapped CI based using a subset of all reps that occur in that data frame
### Note that this is a special version of 'boot.WAD.func', to be used in paired designs where, e.g., 16O reps have corresponding 18O reps, and so the bootstrapping needs to preserve those pairings
#
#     output = boot.WAD.paired.func(X1, X2, vars=c("density.g.ml", "copies", "tube", "pair"), CI=0.90, draws=1000, size=NULL)
#
#     X1: data frame with data for treatment 1 that includes x values (e.g., density of DNA) and y values (e.g., number of copies) and the replicate IDs (e.g., tube number)
#     X2: data frame with data for treatment 2 that includes x values (e.g., density of DNA) and y values (e.g., number of copies) and the replicate IDs (e.g., tube number)
#     vars: vector of variable names for the x, y, replicate ID, and paired ID columns in the data frame; default is c("density.g.ml", "copies" ,"tube", "pair")
#     CI: confidence interval (0-1); default is 0.90
#     draws: number of bootstrap iterations; default is 1000
#     size: the number of reps to draw at each bootstrap iteration; default is the same number of total reps that occur in the data (i.e., the correct way to do a true bootstrap)
#     -------------------------------------------------------
#     output: 
#     list of two lists:
#                  boot.out1: the list of the following output objects for treatment 1
#                         boot.wads: bootstrapped weighted-average densities (vector of length=draws)
#                         obs.wads: data frame of observed weighted average density for each replicate
#                         obs.wad.mean: mean of observed weighted average density for each replicate (single value)
#                         boot.wads.mean: mean of bootstrapped weighted average densities (single value)
#                         boot.wads.median: median of bootstrapped weighted average densities (single value)
#                         boot.wads.CI: confidence interval of bootstrapped weighted average densities (named vector of length=2)
#                         message: warning message listing replicates that had no occurrences (i.e., all y values for a rep are 0); value for message is "none" when all replicates are present (single character value)
#                  boot.out2: the list of the following output objects for treatment 2
#                         boot.wads: bootstrapped weighted-average densities (vector of length=draws)
#                         obs.wads: data frame of observed weighted average density for each replicate
#                         obs.wad.mean: mean of observed weighted average density for each replicate (single value)
#                         boot.wads.mean: mean of bootstrapped weighted average densities (single value)
#                         boot.wads.median: median of bootstrapped weighted average densities (single value)
#                         boot.wads.CI: confidence interval of bootstrapped weighted average densities (named vector of length=2)
#                         message: warning message listing replicates that had no occurrences (i.e., all y values for a rep are 0); value for message is "none" when all replicates are present (single character value)
#
#     notes:    requires the function 'WAD.func'
# 
#     Written by Ben Koch


  boot.WAD.paired.func <- function(X1, X2, vars=c("density.g.ml", "copies", "tube", "pair"), CI=0.90, draws=1000, size=NULL){

    # Create dataframes of only x, y, rep, and pair: 
     data1 <- data.frame(x=X1[,vars[1]], y=X1[,vars[2]], rep=factor(X1[,vars[3]]), pair=factor(as.character(X1[,vars[4]])))
     data2 <- data.frame(x=X2[,vars[1]], y=X2[,vars[2]], rep=factor(X2[,vars[3]]), pair=factor(as.character(X2[,vars[4]])))

    # Get the levels of the pairs for each group and put them in order:
     levels.g1 <- levels(factor(as.character(data1$pair)))[order(levels(factor(as.character(data1$pair))))]
     levels.g2 <- levels(factor(as.character(data2$pair)))[order(levels(factor(as.character(data2$pair))))]

    # Test that the levels are identical between the groups:
     if (length(levels.g1) != length(levels.g2)){
       stop("treatments 1 & 2 contain some unpaired replicates")
     } else if (sum(levels.g1 != levels.g2) > 0){
       stop("treatments 1 & 2 contain some unpaired replicates")
     }

    # Test that the number of reps equals the number of pairs within each group:
     if (length(levels(data1$rep)) != length(levels(data1$pair)) | length(levels(data2$rep)) != length(levels(data2$pair))){
       stop("number of replicates does not match number of pairs in treatment 1 and/or treatment 2")
     }

    # Calculate observed weighted average density (WAD) for each rep:
     #Treatment 1:
     obs.wads1 <- data.frame(matrix(nrow=length(levels(data1$rep)), ncol=2))
     names(obs.wads1) <- c("wad", "rep")
     for (r in 1:length(levels(data1$rep))){
       obs.wads1$rep[r] <- levels(data1$rep)[r]
       obs.wads1$wad[r] <- WAD.func(y=data1$y[data1$rep == levels(data1$rep)[r]], x=data1$x[data1$rep == levels(data1$rep)[r]])
        }
      obs.wads1$rep <- factor(obs.wads1$rep)

     #Treatment 2:
     obs.wads2 <- data.frame(matrix(nrow=length(levels(data2$rep)), ncol=2))
     names(obs.wads2) <- c("wad", "rep")
     for (r in 1:length(levels(data2$rep))){
       obs.wads2$rep[r] <- levels(data2$rep)[r]
       obs.wads2$wad[r] <- WAD.func(y=data2$y[data2$rep == levels(data2$rep)[r]], x=data2$x[data2$rep == levels(data2$rep)[r]])
        }
      obs.wads2$rep <- factor(obs.wads2$rep)

    # Paired Bootstrapping: Calculate a bootstrap vector of mean WADs across reps in exactly the same way for each treatment group:
     if (is.null(size)){
       size <- dim(obs.wads1)[1]
     }
     boot.wads1 <- boot.wads2 <- numeric()
     for (i in 1:draws){
       indices <- sample.vec(1:dim(obs.wads1)[1], size, replace=TRUE)
       boot.wads1[i] <- mean(obs.wads1$wad[indices], na.rm=T)
       boot.wads2[i] <- mean(obs.wads2$wad[indices], na.rm=T)
     }
     boot.wads.CI1 <- quantile(boot.wads1, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
     boot.wads.CI2 <- quantile(boot.wads2, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)
     reps.NAs1 <- obs.wads1$rep[is.na(obs.wads1$wad)]
     if (length(reps.NAs1) == 0){
       message1 <- "none"
     } else  message1 <- paste("Warning: no occurrences in rep ", paste(reps.NAs1, collapse=" & "), sep="")
     reps.NAs2 <- obs.wads2$rep[is.na(obs.wads2$wad)]
     if (length(reps.NAs2) == 0){
       message2 <- "none"
     } else  message2 <- paste("Warning: no occurrences in rep ", paste(reps.NAs2, collapse=" & "), sep="")

    # Return results as a list of lists:
     boot.out1 <- list(boot.wads=boot.wads1, obs.wads=obs.wads1, obs.wad.mean=mean(obs.wads1$wad, na.rm=T), boot.wads.mean=mean(boot.wads1, na.rm=T), boot.wads.median=median(boot.wads1, na.rm=T), boot.wads.CI=boot.wads.CI1, message=message1)
     boot.out2 <- list(boot.wads=boot.wads2, obs.wads=obs.wads2, obs.wad.mean=mean(obs.wads2$wad, na.rm=T), boot.wads.mean=mean(boot.wads2, na.rm=T), boot.wads.median=median(boot.wads2, na.rm=T), boot.wads.CI=boot.wads.CI2, message=message2)

  return(list(boot.out1=boot.out1, boot.out2=boot.out2))

  }
