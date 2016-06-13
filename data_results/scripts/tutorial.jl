## julia script for the tutorial to follow along
## from CF table (or gene trees), to estimated network
## and bootstrap with summary
## Claudia May 2016

Pkg.update()
using PhyloNetworks
using DataFrames
using Gadfly
pwd() ## we need to be where tutorial files are: baseline.gamma0.3_n30

# read/write
# note: the first time a function is called, it takes longer because it compiles
net = readTopology("(((A,(B)#H1:::0.9),(C,#H1:::0.1)),D);")
writeTopology(net)

# plot
plot(net)
# save a network plot as PDF
p=plot(net)
draw(PDF("plot.pdf",4inch,4inch),p)

# root the network on a different outgroup
rootatnode!(net,"A")
# plot again to see new root
plot(net)


## SNaQ estimation:
buckyCF = readTableCF("bucky-output/1_seqgen.CFs.csv")
tre = readTopology("bucky-output/1_seqgen.QMC.tre")

net0 = snaq!(tre,buckyCF,hmax=0, filename="snaq/net0_bucky", seed=123)
net1 = snaq!(net0,buckyCF,hmax=1, filename="snaq/net1_bucky", seed=456)
net2 = snaq!(net1,buckyCF,hmax=2, filename="snaq/net2_bucky", seed=789, runs=5)

plot(net0)
plot(net1)
plot(net2)
plot(net1, showGamma=true)

 # troubleshooting:
vnet = readMultiTopology("snaq/net1_bucky.networks")
plot(vnet[1]) # best network
rootatnode!(vnet[1],"6") ## outgroup=1
plot(vnet[1])
plot(vnet[2])
rootatnode!(vnet[2],"6")
plot(vnet[2])

## ---- end of part 1 ---------------

# choice of h
scores = [net0.loglik, net1.loglik, net2.loglik]
plot(x=collect(0:2), y=scores, Geom.point, Geom.line)

# bootstrap from bucky's credibility intervals for CFs
buckyDat = readtable("bucky-output/1_seqgen.CFs.csv")
bootnet = bootsnaq(net0, buckyDat, hmax=1, nrep=100, filename="snaq/bootsnaq1_buckyCI")

bootnet = readMultiTopology("snaq/bootsnaq1_buckyCI.out")
length(bootnet)

# summarizing bootstrap
BStable, tree1 = treeEdgesBootstrap(bootnet,net1)
plot(tree1)
showall(BStable)
BStable[BStable[:proportion] .< 1.0, :]
plot(tree1, edgeLabel=BStable)
plot(net1,  edgeLabel=BStable)
plot(net1, edgeLabel=BStable[BStable[:proportion] .< 100.0, :])


BSn, BSe, BSc, BSgam, BSedgenum = hybridBootstrapSupport(bootnet, net1);

# Percentage of bootstrap trees with an edge from the same sister clade to the same hybrid clade:
plot(net1, edgeLabel=BSe[[:edge,:BS_hybrid_edge]])
BSe # bootstrap frequencies associated to edges
BSc # makeup of all clades
BSc[:taxa][BSc[:H7]] # list of taxa in this clade

# Bootstrap support for the full reticulation relationships in the network, one at each hybrid node (support for same hybrid with same sister clades)
plot(net1, nodeLabel=BSn[[:hybridnode,:BS_hybrid_samesisters]])
# Bootstrap support for hybrid clades, shown on the parent edge of each node with positive hybrid support
plot(net1, edgeLabel=BSn[BSn[:BS_hybrid].>0, [:edge,:BS_hybrid]])
BSn # bootstrap frequencies associated to nodes


BSgam # array of gamma values
minimum(BSgam[:,2])
maximum(BSgam[:,2])
mean(BSgam[:,2])
std(BSgam[:,2])

# ------- end of bootstrap -----------

# TICR test: need to be in n15 folder
cd("$(homedir())/Documents/phylo/talks/evolution2016/snaqTutorial/PhyloNetworksTutorial/data_results/n15.gamma0.30.20.2_n300")
pwd()
buckyCF = readTableCF("bucky-output/1_seqgen.CFs.csv") # read observed quartet CF
net0b = readTopology("snaq/net0_bucky.out") # tree estimated earlier with snaq!
net1b = readTopology("snaq/net1_bucky.out") # network estimated earlier
topologyQPseudolik!(net0b, buckyCF)         # update the fitted CFs under net0
fitCF0 = fittedQuartetCF(buckyCF, :long)    # extract them to a data frame
fitCF0
topologyQPseudolik!(net1b, buckyCF)         # update the fitted CFs under net1
fitCF1 = fittedQuartetCF(buckyCF, :long)

fitCF = rename(fitCF0, :expCF, :expCF_net0); # rename column "expCF" to "expCF_net0"
fitCF[:expCF_net1] = fitCF1[:expCF];         # add new column "expCF_net1"
fitCF
writetable("snaq/fittedCF.csv", fitCF)

## now, move to R
