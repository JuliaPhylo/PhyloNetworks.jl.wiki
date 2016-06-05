General instructions [here](https://github.com/crsl4/PhyloNetworks.jl/blob/master/README.md)

introduction
------------

PhyloNetworks is a Julia package for phylogenetic networks with
functions like 

- read/write networks in parenthetical format, 
- plot networks, 
- change the root, 
- estimate the maximum pseudolikelihood network, 
- do bootstrap analysis, and 
- summary of bootstrap results on networks.

Why Julia? Julia is a high-level and interactive programming language
(like R or Matlab), but it is also high-performance (like C). You can
open Julia from the terminal (if you included the julia executable to
your PATH, see
[requirements](https://github.com/crsl4/PhyloNetworks.jl/wiki/Workshop-Requirements))
or with the app.

We suggest to update the Julia packages regularly: `Pkg.update()`, but
be careful of the "build status"
[here](https://github.com/crsl4/PhyloNetworks.jl/blob/master/README.md).
`Pkg.update()` will update to the latest registered version, but you
can also get unregistered changes. More details
[here](https://github.com/crsl4/PhyloNetworks.jl/blob/master/README.md).

Inside Julia, you can use the PhyloNetworks package with 
```julia
using PhyloNetworks
```

To change the directory used by julia in a session, say to a folder named
"tutorial" in your "Desktop", you have 2 options.

- quit your session, navigate to the directory and restart julia there.
- or change the working directory within your Julia session like this
```julia
homedir()  # just to show the command homedir() to extract the path to your home directory
cd("$(homedir())/Desktop/tutorial") # changes the working directory
pwd()      # just to check: print working directory
```

read/write networks: extended Newick format
-------------------------------------------

Recall that in parenthetical format, internal nodes can have a name:
<br><img src="screenshots/intNode.png" width="403">

To represent networks in parenthetical format, we simply need to split
the hybrid node into two nodes with the same name:
<br><img src="screenshots/netNewick.png" width="403">

By convention, the hybrid tag is `# + H,LGT,R + number`, and the minor
hybrid edge leads to a leaf.