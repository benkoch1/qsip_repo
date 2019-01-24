setwd("C:/Users/bkf24/Documents/Graduate_Research/qSIP")

## 1 Import the data (full data table, taxa id table, and treatment table of treatments to perform)

  data.rel <- read.csv("qSIP_data/sample_dataset.txt", sep = "\t")
  taxa.id <- read.csv("qSIP_data/sample_taxa_ID.txt", sep = "\t")
  Tcompare <- read.table("qSIP_data/sample_treatment_comparisons.txt", header=TRUE, sep="\t", colClasses=c("numeric","factor","character","character","character","numeric","character"))

  names(data.rel) = c("Sample_ID","Density_g_ml", "DNA_ng_uL", 
                      "Isotope_Treatment", "Soil_isotope", 
                      "Fraction", "Tube", "Total_16S_copies", 
                      "X1", "X2") # could call them taxon 1, taxon 2


## 2 Data analysis
  ## 2.1 Calculate gene copy number

    data.copies <- data.rel$Total_16S_copies *  data.rel[,9:(ncol(data.rel))]
    head(data.copies, 3)
    # where data.rel[,9:(ncol(data.rel))] refers to all relative abundance columns for each taxon


  ## 2.2. Add data from the original data frame back in
  # Add sample ID, laboratory data, and density columns to data.copies data frame.

    data.copies <- cbind(data.rel[,1:8], data.copies)
    head(data.copies, 3)


  ## 2.3. Transform wide data frame into a long data frame
  # Melt the relative abundance (data.rel) and gene copy (data.copies) data frames into a long format:

    # First, for the relative abundance data
    library(reshape2)
    data.rel.melted <- melt(data.rel, id=c("Sample_ID", "Isotope_Treatment", "Tube", "Fraction", "Soil_isotope", "Density_g_ml", "DNA_ng_uL", "Total_16S_copies"), 
    variable.name="taxon", value.name="rel.abundance") 
    head(data.rel.melted, 3)

    # Then for the gene copy data
    data.copies.melted <- melt(data.copies, id=c("Sample_ID", "Isotope_Treatment", "Tube", "Fraction", "Soil_isotope", "Density_g_ml", "DNA_ng_uL", "Total_16S_copies"), 
    variable.name="taxon", value.name="copies.ul") 
    head(data.copies.melted, 3)

    # Lastly, Merge the two melted data frames (data.rel.melted, data.copies.melted) together:
    data.melted <- merge(data.copies.melted, data.rel.melted)
    head(data.melted, 3)


  ## 2.4. Perform all.taxa.calcs function

    source("all.taxa.calcs.R")                  #all.taxa.calcs
    source("sample.vec.R")                      #sample.vec
    source("WAD.func.R")                        #WAD.func
    source("boot.TUBE.func.R")                  #boot.TUBE.func
    source("diff.wad.calc.R")                   #diff.wad.calc
    source("MW.calc.R")                         #MW.calc
    source("ape.calc.R")                        #ape.calc
    source("r.calc.R")                          #r.calc
    source("f.calc.R")                          #f.calc
    source("comparison.message.R")              #comparison.message

    set.seed(100)

    system.time(all.comparisons<- all.taxa.calcs(X.all=data.melted, comparisons=Tcompare, vars=c( "taxon", "Density_g_ml","copies.ul", "Tube", "Soil_isotope",  "DNA_ng_uL"), CI=0.90, draws=1000, tailed.test=1))
    head(all.comparisons)
