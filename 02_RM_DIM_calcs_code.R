# This code performs the basic qSIP calculations on the data
# There are 20 comparisons, so we will subset the comparisons per ecosystem (5 comparisons each)
# This code only does the grassland (GL) qSIP calcs
# This code is modified by Becky Mau from Michi's Freshwater qSIP data...(and further modified by Ben)


graphics.off()	#close all graphics windows


#Set working directory:
  #ALREADY DONE FOR THIS WORKSPACE IN PREVIOUSLY RUN CODE; only reset it here if loading previously saved workspace (see below)


#Reload the saved workspace resulting from the previous script:
  setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")
  load("qSIP_workspaces/RM_DIM_01/.RData")


#Run all wad.diff, ape, r, & flux calculations for all taxa and all comparisons:
  #NOTES: only wad and ape results are valid; r, f (C fluxes) results are not calculated here (soil data is not specified); note that incubation duration values in Tcompare are made-up to enable running the 'all.taxa.calcs' script (but the made-up durations do not affect any of the results that are returned)
  #       using set.seed ensures that subsequent function calls utilize the same random number seed, so results are replicated exactly)
  #       using system.time calculates how long it took the function to run
  #       set prop.O.from.water=0.327 according to McHugh et al. unpublished data from E. coli pure cultures incubated with 18O-H2O
  #       rename the bootstrapped output files so that they are not overwritten if 'all.taxa.calcs' is re-run
  set.seed(100)
  system.time(all.comparisons <- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare.GL, vars=c("taxon", "Density.g.ml", "copies.ul", "Sample", "iso.treat.eco", "DNA.ng.ul"), growth.model="exponential", prop.O.from.water=0.327, v.frac=50, copies.cell=6, pgC.cell=0.1, CI=0.90, draws=1000, tailed.test=1))
  bootstrapped.filenames <- paste("qSIP_output/", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt"), sep="")
  new.bootstrapped.filenames <- paste("qSIP_output/", "RM_DIM_GL_", c("bootstrapped_wad1.txt", "bootstrapped_wad2.txt", "bootstrapped_wad_diff.txt", "bootstrapped_ape.txt"), sep="")
  file.rename(from=bootstrapped.filenames, to=new.bootstrapped.filenames)
  summary(all.comparisons)
  dim(all.comparisons)


#Write the results (all.comparisons) to a text file:
  dir.create(path=paste(getwd(), "/qSIP_output", sep=""), showWarnings=FALSE)
  write.table(all.comparisons, "qSIP_output/RM_DIM_GL_all_comparisons.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)


#Write the taxa.id dataframe to a text file:
  write.table(taxa.id, "qSIP_output/RM_DIM_GL_taxa_ID.txt", append=F, quote=F, sep="\t", eol="\n", na="NA", dec=".", row.names=F, col.names=T)



#Save workspace:
  save(list=ls(all.names=TRUE), file="qSIP_workspaces/RM_DIM_01-02/.RData", envir=.GlobalEnv)



