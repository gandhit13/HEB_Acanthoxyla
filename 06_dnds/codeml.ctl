seqfile = $codon_alignment             *placeholder_cds_file         * Nucleotide alignment file (CDS)
outfile = $output_file                 *placeholder_output.txt       * Output file name

runmode = -2                           * No tree required (basic one-ratio model)
                                         * 0: user tree;  1: semi-automatic;  2: automatic
                                         * 3: StepwiseAddition; (4,5):PerturbationNNI; -2: pairwise
seqtype = 1                            * 1:codons; 2:AAs; 3:codons-->AAs
model = 2                              * models for codons:
                                           * 0:one, 1:b, 2:2 or more dN/dS ratios for branches
                                       * models for AAs or codon-translated AAs:
                                           * 0:poisson, 1:proportional, 2:Empirical, 3:Empirical+F
                                           * 6:FromCodon, 7:AAClasses, 8:REVaa_0, 9:REVaa(nr=189)
CodonFreq = 2                          * 0:1/61 each, 1:F1X4, 2:F3X4, 3:codon table
NSsites = 0                            * No site variation
fix_blength = 0                        * Branch lengths estimated (no tree file required)
clock = 0                              * No molecular clock
omega = 0.5                            * Initial omega guess
fix_omega = 0                          * Omega is estimated
kappa = 1.0                            * Initial kappa
fix_kappa = 0                          * Kappa is estimated
getSE = 1                              * Get standard errors
RateAncestor = 1                       * Estimate ancestral states

