We can combine the MrBayes analyses across all loci to estimate the proportion of genes
(concordance factor) having a given quartet, for all quartets:
```
$ ../scripts/bucky.pl mb-output/1_seqgen.mb.tar -o bucky-output

Checking for BUCKy version >= 1.4.4...
  BUCKy version: 1.4.4.
  BUCKy version check passed.

Script was called as follows:
perl bucky.pl mb-output/1_seqgen.mb.tar -o bucky-output

Found 6 taxa shared across all genes in this archive, 15 of 15 possible quartets will be run using output from 300 total genes.
Summarizing MrBayes output for 300 genes.
Job server successfully created.

  Analyses complete: 15/15.
  All connections closed.
Total execution time: 57 seconds.
```
The script created a new directory named `bucky-output` (like we asked above), which contains
several tarballs (results from MrBayes, mbsum and from bucky)
```
$ ls
input	bucky-output	mb-output

$ ls bucky-output/
1_seqgen.BUCKy.tar	1_seqgen.mb.tar
1_seqgen.CFs.csv	1_seqgen.mbsum.tar.gz
```
and a `.csv` file (spreadsheet) listing all the 4-taxon sets and their estimated quartet
concordance factors:
```
$ column -s, -t bucky-output/1_seqgen.CFs.csv
taxon1  taxon2  taxon3  taxon4  CF12.34              CF12.34_lo           CF12.34_hi          CF13.24              CF13.24_lo           CF13.24_hi           CF14.23               CF14.23_lo          CF14.23_hi          ngenes
6       2       1       5       1e-05                0                    0                   0.00295              0                    0.00333333333333333  0.99704               0.996666666666667   1                   300
3       6       2       1       0.978613333333333    0.97                 0.983333333333333   0.0104433333333333   0.00666666666666667  0.0166666666666667   0.0109433333333333    0.01                0.0166666666666667  300
4       6       2       1       0.978566666666667    0.97                 0.983333333333333   0.0105133333333333   0.00666666666666667  0.0166666666666667   0.01092               0.01                0.0166666666666667  300
4       3       2       5       0.794383333333333    0.783333333333333    0.803333333333333   0.11491              0.106666666666667    0.123333333333333    0.09071               0.0833333333333333  0.1                 300
3       6       1       5       0.0211933333333333   0.0133333333333333   0.03                0.675353333333333    0.66                 0.69                 0.303453333333333     0.29                0.32                300
3       2       1       5       0.00605333333333333  0.00333333333333333  0.0133333333333333  0.0109366666666667   0.01                 0.0166666666666667   0.983013333333333     0.976666666666667   0.986666666666667   300
4       3       6       2       0.821936666666667    0.81                 0.836666666666667   0.0702466666666667   0.06                 0.08                 0.107816666666667     0.0966666666666667  0.12                300
4       6       2       5       0.01675              0.01                 0.0233333333333333  0.70123              0.686666666666667    0.716666666666667    0.282016666666667     0.266666666666667   0.296666666666667   300
4       3       2       1       0.996616666666667    0.996666666666667    0.996666666666667   0.00336666666666667  0.00333333333333333  0.00333333333333333  1.66666666666667e-05  0                   0                   300
4       3       6       1       0.825576666666667    0.813333333333333    0.84                0.0702366666666667   0.06                 0.08                 0.104186666666667     0.0933333333333333  0.113333333333333   300
4       2       1       5       0.0105166666666667   0.00666666666666667  0.0166666666666667  0.0108766666666667   0.01                 0.0166666666666667   0.978606666666667     0.97                0.983333333333333   300
3       6       2       5       0.0215433333333333   0.0166666666666667   0.03                0.674356666666667    0.656666666666667    0.69                 0.304096666666667     0.29                0.32                300
4       3       1       5       0.79521              0.786666666666667    0.803333333333333   0.114416666666667    0.106666666666667    0.123333333333333    0.0903766666666667    0.0833333333333333  0.0966666666666667  300
4       3       6       5       0.827093333333333    0.82                 0.836666666666667   0.0910966666666667   0.0866666666666667   0.0966666666666667   0.08181               0.0766666666666667  0.09                300
4       6       1       5       0.01645              0.01                 0.0233333333333333  0.698423333333333    0.683333333333333    0.713333333333333    0.285126666666667     0.27                0.3                 300
```
<br><img src="screenshots/CFtable.png" width="800">

This will be the input to
[SNaQ](https://github.com/crsl4/PhyloNetworks.jl/wiki/PhyloNetworks:-estimate-&-plot-phylogenetic-networks):
to estimate a phylogenetic tree or network.
SNaQ will also need a topology to start the network search,
like a first estimate of a species tree. We can use a tree from Quartet MaxCut (next step).
Alternatively, we can run RAxml on each locus and then run ASTRAL
[(here)](https://github.com/crsl4/PhyloNetworks.jl/wiki/Gene-Trees:-RAxML).

Back to bucky analyses: If the tree samples from MrBayes have already been summarized with
`mbsum`, the script `bucky.pl` can take these in (instead of tree samples from MrBayes)
using the option `-s`. In this case, the output files from `mbsum` need to be bundled together,
like this for instance: `tar czf my-mbsum.tar.gz *.in` if the `mbsum` files end with `.in`.
An example of such bundle is `bucky-output/1_seqgen.mbsum.tar.gz`.
Then run `bucky.pl` like this:
`bucky.pl my-mbsum.tar.gz -s -o bucky-output`.

Next: get a species tree from quartet CFs with
[Quartet MaxCut](https://github.com/crsl4/PhyloNetworks.jl/wiki/Species-tree-from-quartet-CFs:-QMC).