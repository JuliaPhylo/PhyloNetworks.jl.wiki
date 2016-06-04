This tutorial covers steps to go from a bunch of multiple alignments
(aligned gene sequences, or loci) to a phylogenetic network displaying the relationships
between the species in the alignments:

- [TICR](https://github.com/nstenz/TICR) pipeline

    - analyze each locus with MrBayes
    - do concordance analysis with BUCKy on each set of 4 taxa
    - summarize all quartet concordance factors (CFs)
    - estimate a species tree using Quartet MaxCut

  We will also cover an alternative pipeline to
  
    - analyze each locus with RAxML, including bootstrap
    - estimate a species tree with ASTRAL

- Julia package [PhyloNetworks](https://github.com/crsl4/PhyloNetworks.jl)
  with SNaQ (Species Network applying Quartest)

    - read the quartet concordance factors
    - estimate a phylogenetic network (end of Part 1)
    - choice of the number of reticulations (starts Part 2)
    - run a bootstrap analysis
    - plot bootstrap support for tree edges, and for hybridizations

- TICR test in the R package [phylolm](https://github.com/lamho86/phylolm)
  (Testing Incongruence Checking in R)

   - test if a population tree with the coalescent (ILS only) is adequate
     to explain the quartet concordance factors
   - identify taxa involved in outlier quartets
