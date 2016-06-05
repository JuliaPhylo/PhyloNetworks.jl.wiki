### Operating System

We will support Linux and Mac during the workshop.
Julia runs on Windows, but far less smoothly so Windows support is not guaranteed.
[Julia Box](https://www.juliabox.org/) is an online alternative that does *not* require
any installation (see below).

### Software installation

Please install these, prior to the workshop:

- [Julia](http://julialang.org/downloads/). Scroll down to "Julia (command line version)",
  then download and run the installer that matches your system.
  If you need to install Julia from source, click on the "github" link, then scroll down
  for installation instructions.

  For most participants, the installer should work smoothly and fast.
  If this installer doesn't work and you need to install from source, compilation can take a
  while, so we **strongly recommend** that you install Julia prior to the workshop.

  To be able to run Julia from anywhere in a terminal, you need to add the julia executable
  to your path, or to have a link to it in a directory that is already in your path.
  For the first option on a Mac, you can open your bash profile (typically in `~/.bash_profile`)
  and add this line:
  ```export PATH="$PATH:/Applications/Julia-0.4.5.app/Contents/Resources/julia/bin"```


- [PhyloNetworks](https://github.com/crsl4/PhyloNetworks.jl) package (for network estimation).
  To install it, simply open Julia (open the app or type `julia` on the command line)
  and do this: `Pkg.add("PhyloNetworks")`.

- [R](https://cran.r-project.org) (for TICR test)

- R package [phylolm](https://github.com/lamho86/phylolm) which you can install from within
  R like this: `install.packages("phylolm")`.

- the [TICR pipeline](https://github.com/nstenz/TICR) will be demonstrated,
  but there will not be enough time to run the
  full analysis of a large data set. Running it requires the prior installation of
  [MrBayes](http://mrbayes.sourceforge.net/download.php),
  [BUCKy](http://www.stat.wisc.edu/~ane/bucky/downloads.html),
  [RAxML](https://github.com/stamatak/standard-RAxML)
  and [Quartet MaxCut](http://research.haifa.ac.il/~ssagi/software/QMCN.tar.gz).

### Julia Box

This website [Julia Box](https://www.juliabox.org/) lets you run Julia within a browser:
no set-up. It requires a browser only. Log in with any Google account.

In the "Console" tab, type

    /opt/julia-0.4.5/bin/julia
    Pkg.add("PhyloNetworks")

then click back to the "IJulia" notebook tab to run a new (or previously used) notebook.
Your environment will be saved after you close your browser. Next time you log in
with the same Google account, you will *not* need to reinstall PhyloNetworks
(with `Pkg.add`) like the first time.

To upload data files, click on the "Files" tab. You can then click back to the Console
to create directories and organize your files in there, using a regular Unix shell.
We can then use these (data) files in the Julia notebook, which will look like this
in your browser.

<br><img src="screenshots/juliabox.png" width="700">


### Can I bring and analyze my own data?

Definitely.

The upstream analyses can take a while, typically longer than the duration of the workshop
(except for very few taxa), so we recommend that you run MrBayes + BUCKy or RAxML + ASTRAL
prior to the workshop and bring their results, that is:
- either a table of concordance factors and a first (rough) estimate of a species tree
- or a list of gene trees, a first (rough) estimate of a species tree, and a list of files
  containing bootstrap trees, one for each gene.

See pages on this topic for scripts and detailed instructions to get there.

To analyze your data with PhyloNetworks during the timeframe of the workshop,
we recommend less than 30 taxa. Tools for multiple alleles are available,
but for now they have not been optimized (they're slow!) and not thouroughly tested yet
(more on this in the next release!).

