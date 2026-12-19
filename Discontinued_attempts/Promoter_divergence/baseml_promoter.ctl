seqfile = placeholder.phy
outfile = placeholder_baseml_output.txt

noisy = 0         * 0,1,2,3: how much rubbish on the screen
verbose = 0       * 1: detailed output, 0: concise output
runmode = 0       * user tree — with 2 taxa this gives one branch = pairwise distance
model = 7         * 7:REV/GTR
clock = 0          * No molecular clock
fix_kappa = 0      * Kappa is estimated, this gets ignored under model=7
kappa = 2          * initial or fixed kappa, this also gets ignored under model=7
fix_alpha = 0      * estimates alpha from the data rather than fixing it
alpha = 0.5        * BASEML's starting guess of alpha because it works out the real value
ncatG = 4          * number of gamma rate categories for the gamma mode
getSE = 1          * Get standard errors
RateAncestor = 0   * Skip ancestral state estimation
