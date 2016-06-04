The sequence alignments, one for each gene, are in nexus format and bundled in a tarball.
We first navigate to the data directory:
```
$ cd baseline.gamma0.3_n300/
$ ls input/
1_seqgen.in	1_seqgen.tar.gz
```

`1_seqgen.tar.gz` is a tarball that contains all 300 alignments:
```
$ tar -ztf input/1_seqgen.tar.gz
1_seqgen100.nex
1_seqgen101.nex
1_seqgen102.nex
1_seqgen103.nex
1_seqgen104.nex
...
1_seqgen97.nex
1_seqgen98.nex
1_seqgen99.nex
1_seqgen9.nex
```
The first alignment in `input/1_seqgen.tar.gz/1_seqgen1.nex` looks like this,
showing only 6 taxa and 500 bp (for faster analyses during the workshop):
<br><img src="screenshots/locus1.png" width="403">

Next:
[gene trees with MrBayes](https://github.com/crsl4/PhyloNetworks.jl/wiki/Gene-Trees:-MrBayes)
