Types of input
--------------

To run SNaQ, you need
- data extracted from sequence alignments:
  - a list of estimated **unrooted** gene trees (e.g. from RAxML), or
  - a table of concordance factors (CF) (e.g. from BUCKy)

- a starting topology (e.g. from Quartet MaxCut or ASTRAL, or RAxML tree from a single gene...)

List of estimated unrooted gene trees: plain text file with one tree per line
in parenthetical format.
<br><img src="screenshots/treefile.png" width="800">

Table of CF: plain text file or comma-separated file, obtained from TICR pipeline.
<br><img src="screenshots/CFtable.png" width="800">

Starting topology: tree or network in parenthetical format
<br><img src="screenshots/startTree.png" width="400">

Network estimation
------------------

SNaQ estimates **unrooted** explicit networks with a maximum pseudolikelihood approach.

Read the data into Julia:
```julia
buckyCF = readTableCF("bucky-output/1_seqgen.CFs.csv")
```
or
```julia
raxmlCF = readTrees2CF("raxml/besttrees.tre", writeTab=false, writeSummary=false)
```
For the starting topology, the Quartet MaxCut tree is saved in one
file, whereas the ASTRAL tree is saved at the end of a list of
bootstrap trees:
```julia
tre = readTopology("bucky-output/1_seqgen.QMC.tre")
```
or
```julia
astraltree = readMultiTopology("astral/astral.tre")[102] # main tree with BS as node labels
```

Estimate the best network from bucky's quartet CF and `hmax` number of hybridizations:
```julia
net0 = snaq!(tre,buckyCF,hmax=0, filename="snaq/net0_bucky")
net1 = snaq!(net0,buckyCF,hmax=1, filename="snaq/net1_bucky")
net2 = snaq!(net1,buckyCF,hmax=2, filename="snaq/net2_bucky")
```

By default, each optimization will do 10 runs (`runs=10`).
To estimate the best network from raxml's gene trees, the command is the same, except
for the input data:
```julia
net1r = snaq!(net0,raxmlCF, hmax=1, filename="snaq/net1_raxml")
```

We can see the estimated networks with plot:
```julia
plot(net0)
plot(net1)
plot(net2)
plot(net1, showGamma=true)
```
<br><img src="screenshots/net1_gamma.png" width="403">

Output files
------------

- `.out` file: contains the best network among all runs, and the best
  network per run, includes also the pseudolikelihood score and the
  computation time.
  <br><img src="screenshots/out.png" width="800">

- `.networks` file: contains the networks obtained by switching the
  hybrid node inside each cycle (because of potential identifiabiliy issues).
  <br><img src="screenshots/networks.png" width="800">

  <br><img src="screenshots/directionID.png" width="500">

- `.log` file: description of each run, convergence criterion, seed information
  <br><img src="screenshots/log.png" width="800">

- `.err` file: seed information on runs that failed.
  <br><img src="screenshots/err.png" width="503">

  Example: `Total errors: 1 in seeds [4545]`, you will need to run the
  following function on the same settings that caused the error:
  `snaqDebug(tree,data,seed=4545)`.

Suggestions
-------------------------------
- For big datasets, do only one run first to get an idea of computing time:
```julia
net1 = snaq!(net0,buckyCF,hmax=1, filename="snaq/net1_bucky", runs=1)
```
- Whenever possible, do many independent runs (default `runs=10`) to avoid getting stuck on local maxima. You do not need to do all runs sequentially, you can parallize by doing few runs on different computers.
- Increase the number of hybridizations sequentially:
  `hmax=0,1,2,...`, and use the best network at `h-1` as starting
  point to estimate the best network at `h`.
- For long jobs, run as a script in the terminal: `julia myscript.jl`,
  arguments are saved as a vector called `ARGS`


Troubleshooting
---------------
The network does not make any sense!

Recall:
- The root is meaningless, use the rooting functions
- Identifiability issues: check out the `.networks` file, and its pseudolikelihood scores.
```julia
vnet = readMultiTopology("snaq/net1_bucky.networks")
```
- Level-1 assumption: no intersecting cycles, so maybe no more hybridizations can be added if
  number of taxa is small
<br><img src="screenshots/level1.png" width="503">
- The bigger the network to estimate, the more genes are needed (compare bootstrap results between 30 genes and 300 genes).

Documentation
-------------

- General documentation [here](https://crsl4.github.io/PhyloNetworks.jl/latest)
- Inside Julia: `?plot`


Help/bugs/errors
----------------

- PhyloNetworks [google group](https://groups.google.com/forum/#!forum/phylonetworks-users)
- [Issues in Github](https://github.com/crsl4/PhyloNetworks.jl/issues)
- Email claudia@stat.wisc.edu


Next: how to [choose](https://github.com/crsl4/PhyloNetworks.jl/wiki/Choice-of-number-of-hybridizations)
the number of reticulations.