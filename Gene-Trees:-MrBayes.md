We want to analyze each of all 300 loci with MrBayes.
First, make sure you have MrBayes installed:
```
$ which mb
/Users/ane/bin/mb
```
Next, choose settings for MrBayes: model, prior for branch lengths etc.
Save them in a MrBayes block. Below: HKY model, 1 million generations,
3 chains (1 cold & 2 heated), 3 independent runs:
```
$ cat ../scripts/mbblock.txt
begin mrbayes;
set nowarnings=yes;
set autoclose=yes;
lset nst=2;
mcmcp ngen=1000000 burninfrac=.25 samplefreq=200 printfreq=100000
diagnfreq=100000 nruns=3 nchains=3 temp=0.40 swapfreq=10;
mcmc;
sumt;
end;
```
We are ready to analyze all 300 loci with MrBayes:
```
$ ../scripts/mb.pl input/1_seqgen.tar.gz -m ../scripts/mbblock.txt -o mb-output

Script was called as follows:
perl mb.pl input/1_seqgen.tar.gz -m ../scripts/mbblock.txt -o mb-output

Appending MrBayes block to each gene... done.

Job server successfully created.

  Analyses complete: 300/300.
  All connections closed.
Total execution time: 1 hour, 9 minutes, 43 seconds.
```
That was on a simple laptop. If a cluster is available, analyses can be parallelized
by adding an option `--machine-file hosts.txt`, where `hosts.txt` is a simple text
file listing the machines available to use, in the format `user_name@machine_address`.
This file might look like this:
<br><img src="screenshots/hosts.png" width="300">


The script created a new directory named `mb-output` (like we asked above),
which contains a compressed tarball of all MrBayes output: `mb-output/1_seqgen.mb.tar`
```
$ ls
input	mb-output

$ ls mb-output/
1_seqgen.mb.tar	1_seqgen.tar.gz

$ tar -ztf mb-output/1_seqgen.mb.tar
1_seqgen100.nex.tar.gz
1_seqgen101.nex.tar.gz
1_seqgen103.nex.tar.gz
1_seqgen102.nex.tar.gz
1_seqgen106.nex.tar.gz
...
1_seqgen99.nex.tar.gz
1_seqgen9.nex.tar.gz
1_seqgen96.nex.tar.gz
1_seqgen105.nex.tar.gz
```
Decompressing and looking into the result file for the first locus, we find a bunch of output
including the log from MrBayes (useful to track down bugs, if any) and the sample of
trees from each run (`*.t`), which will serve as input for BUCKy.
```
$ ls mb-output/1_seqgen.mb/1_seqgen1.nex
1_seqgen1.nex.ckp	1_seqgen1.nex.parts	1_seqgen1.nex.run3.p
1_seqgen1.nex.ckp~	1_seqgen1.nex.run1.p	1_seqgen1.nex.run3.t
1_seqgen1.nex.con.tre	1_seqgen1.nex.run1.t	1_seqgen1.nex.trprobs
1_seqgen1.nex.log	1_seqgen1.nex.run2.p	1_seqgen1.nex.tstat
1_seqgen1.nex.mcmc	1_seqgen1.nex.run2.t	1_seqgen1.nex.vstat

```

Next: combining gene trees samples to get concordance factors with
[BUCKy](https://github.com/crsl4/PhyloNetworks.jl/wiki/Quartet-CF:-BUCKy).