TICR facilitates parallel analyses of all loci, using several machines in a cluster,
to handle very many genes, and many loci (very many quartets).
TICR can define recombinational loci with MDL, if the alignment is very long
(like one chromosome), but we do not cover this first step here.
We assume that loci are already given.
<!-- and that any recombination event within a locus did not change the tree topology at that locus.-->

General instructions are given
[here](https://github.com/crsl4/PhyloNetworks/blob/master/docs/src/man/ticr_howtogetQuartetCFs.md).

We are showing here the commands and results for the analysis of
the data set in `baseline.gamma0.3_n300`.

Go to:

- the [data](https://github.com/crsl4/PhyloNetworks.jl/wiki/The-Data)
- gene trees with [MrBayes](https://github.com/crsl4/PhyloNetworks.jl/wiki/Gene-Trees:-MrBayes)
- combining gene trees samples to get concordance factors:
  [BUCKy](https://github.com/crsl4/PhyloNetworks.jl/wiki/Quartet-CF:-BUCKy)
- species tree from quartet CFs:
  [Quartet MaxCut](https://github.com/crsl4/PhyloNetworks.jl/wiki/Species-tree-from-quartet-CFs:-QMC)
- gene trees and species tree with
  [RAxML](https://github.com/crsl4/PhyloNetworks.jl/wiki/Gene-Trees:-RAxML)
   & ASTRAL

<!-- change prompt to simplify screen output: export PS1="$ " -->
