
This beta verion of the qSIP package is for use in the ECOSS lab at NAU.

The R functions in this package were written by Ben Koch (ben.koch@nau.edu).

The documentation for the various qSIP functions in the package is incomplete (look within the files for each function itself).  If you have questions that aren't answered in the documentation, ask Ben.

This version of the qSIP package is intended to provide reliable qSIP calculations only for WAD (weighted-average density) and ape (atom percent excess, which is actually expressed as excess atom fraction).

The qSIP functions for growth and carbon flux are still under development.

If you choose to use this version of the qSIP package to calculate additional quantities such as r (growth rate) or f (carbon flux into biomass), those results should be considered preliminary; believe those values at your own peril!

Note that the p-values for the difference in weighted-avearge density are not reliable for small sample sizes (which is the case for most qSIP datasets that have only a few replicates per treatment).  A much better criterion for assessing a significant difference among treatments in WAD is to check whether or not the confidence intervals overlap zero.

If you have questions, get mysterious error messages, don't believe your results, or need help figuring out how to run these functions on your data, ask Ben (ben.koch@nau.edu).



Instructions for analyzing data unsing this qSIP package:

1) These instructions describe how to run the script '01_BH_OTU_calcs_code.R', which performs basic qSIP calculations on Becky & Bruce's dual-isotope soil incubation data.  That data is in the "qSIP_EAF_release/qSIP_data" directory.

2) Create and name a working directory somewhere on the computer.  This folder will contain your analysis script and all output.

3) Find the directory containing the qSIP package; this should be: "qSIP_EAF_release" in the root directory "Mac"

4) Copy the file '01_BH_OTU_calcs_code.R' or '01_BH_OTU_calcs_code_piecemeal.R' from this directory into your own working directory created above (you can rename the file if you like).
		(These files are essentially the same, however '01_BH_OTU_calcs_code_piecemeal.R' splits up the calculations into 7 chunks of 300 OTUs each (and then glues the results back together),
		whereas '01_BH_OTU_calcs_code.R' performs the calculations on all 2100 OTUs at once.  The two scripts yield identical results; however '01_BH_OTU_calcs_code_piecemeal.R' runs much faster.)

5) Whichever file you choose, open your copy of the script and set the correct working directory and the correct paths to the qSIP package and input data.
		i.e., change 'setwd("/Users/bk/Research/Projects/SIP_Modeling/qSIP")' to 'setwd(path/to/my/local/working/directory/created/above)'
					and change 'func.path <- "/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_repo"' to 'func.path <- "/qSIP_EAF_release"'
					and change 'data.path <- "/Users/bk/Research/Projects/SIP_Modeling/qSIP/qSIP_data"' to 'func.path <- "/qSIP_EAF_release/qSIP_data"' (or wherever your input data is located)

6) Open R.  If you haven't yet installed the "reshape2" package, do so now (once you do this you won't have to do it again).
		To install the package, type the following into R and follow the on-screen instructions: "install.packages("reshape2", dependencies=T)"

7) Run the entire script in R (i.e., Select all, copy, paste into an open R console, and press enter. Or use your favorite IDE/GUI/editor, like RStudio).

8) Note: the OTU-level data may take several hours to run on the lab machine (as noted above, running '01_BH_OTU_calcs_code_piecemeal.R' will be much faster than '01_BH_OTU_calcs_code.R').
    To run a shorter, 'example' dataset that only takes a few minutes, follow the instructions near the end of the script to run the calculations on the 'data.melted.1.20' data frame.

9) Note: if the script is re-run, output files from the previous run will be overwritten.  To prevent them from being overwritten, rename and/or copy them to another folder before re-running the script.
