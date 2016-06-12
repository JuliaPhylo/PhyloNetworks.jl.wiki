## julia script to analyze the baseline gamma0.3 nloci=300
## case starting on CF table (option to use list of gene trees)
## not tutorial to follow in class, see tutorial.jl
## Claudia May 2016


Pkg.update()
using PhyloNetworks
using DataFrames
using Gadfly

interactive = false
# turn this to true to run things interactively: to include plots,
# or to read networks estimated previously from a file, etc.

# data: bucky CF table then RAxML gene trees:
buckyCF = readTableCF("bucky-output/1_seqgen.CFs.csv")
raxmlCF = readTrees2CF("raxml/besttrees.tre", writeTab=false, writeSummary=false)
# starting trees:
astraltree = readMultiTopology("astral/astral.tre")[102] # main tree with BS as node labels
qmctree = readTopology("bucky-output/1_seqgen.QMC.tre")
hardwiredClusterDistance(astraltree, qmctree, false)
# if this is 0, the 2 trees have the same topology
# n15: 0
if interactive
 plot(astraltree, useEdgeLength=true)
 plot(qmctree,    useEdgeLength=true)
end

# create directory  "snaq" in the terminal before, or:
if !isdir("snaq") mkdir("snaq") end

# estimate networks from bucky's CFs
if !interactive
 net0b = snaq!(astraltree,buckyCF,hmax=0, filename="snaq/net0_bucky")
 net1b = snaq!(net0b,     buckyCF,hmax=1, filename="snaq/net1_bucky")
 net2b = snaq!(net1b,     buckyCF,hmax=2, filename="snaq/net2_bucky")
 scoresb = [net0b.loglik, net1b.loglik, net2b.loglik]
 hmaxb = 2
 if net2b.numHybrids == 2
  hmaxb = 3
  net3b = snaq!(net2b,   buckyCF,hmax=3, filename="snaq/net3_bucky")
  push!(scoresb, net3b.loglik)
 end
 ## for n6 bucky (keep until made plot):
 ##    4-element Array{Float64,1}:
 ## 61.2753
 ## 19.671
 ##  2.26691
 ##  2.26691
 plot(x=collect(0:hmaxb), y=scoresb)

 # estimate networks from raxml's gene trees
 net0r = snaq!(astraltree,raxmlCF,hmax=0, filename="snaq/net0_raxml")
 net1r = snaq!(net0r,     raxmlCF,hmax=1, filename="snaq/net1_raxml")
 net2r = snaq!(net1r,     raxmlCF,hmax=2, filename="snaq/net2_raxml")
 net2rT= snaq!(net0r,     raxmlCF,hmax=2, filename="snaq/net2T_raxml")
 scoresr = [net0r.loglik, net1r.loglik, net2r.loglik]
 hmaxr = 2
 if net2r.numHybrids == 2
  hmaxr = 3
  net3r = snaq!(net2r,   raxmlCF,hmax=3, filename="snaq/net3_raxml")
  push!(scoresr, net3r.loglik)
 end

else # interactive mode: read in the networks, previously estimated
 net0b = readTopology("snaq/net0_bucky.out")
 net1b = readTopology("snaq/net1_bucky.out")
 net2b = readTopology("snaq/net2_bucky.out")
 net3b = readTopology("snaq/net3_bucky.out")

 net0r = readTopology("snaq/net0_raxml.out")
 net1r = readTopology("snaq/net1_raxml.out")
 net2r = readTopology("snaq/net2_raxml.out")
 net3r = readTopology("snaq/net3_raxml.out")
end

# extract expected CFs under a network to compare with those
# under a tree used by TICR test to reject the tree
topologyQPseudolik!(net1b,buckyCF)
dfObsExpCF(net1b)
# fixit: improve function for long or wide format, then export to file

# compare networks obtained from bucky's CF vs. raxml's gene trees
# h=0: compare unrooted trees, RF distance
hardwiredClusterDistance(net0b, net0r,      false)
hardwiredClusterDistance(net0b, astraltree, false) # n15: 0
# to compare networks with h=1 or more, we must use root=true and
# root both networks in the "same" place prior to computing the HWC distance.
rootatnode!(net1b, "15") # re-root at outgroup "15" if possible, or "6"
rootatnode!(net1r, "15")
hardwiredClusterDistance(net0b, net0r, true)

# choose h
if interactive
  plot(x=collect(0:hmaxb), y=scoresb, Geom.point, Geom.line)
end

# bootstrap from bucky's credibility intervals for CFs
buckyDat = readtable("bucky-output/1_seqgen.CFs.csv")
hbest = 2;
mainseed = 53146
srand(mainseed)
seeds = round(Int64,floor(rand(20)*100000)) # seeds to sample bootstrap data
for (i in 1:20)
  println("""bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=$(seeds[i]), filename="snaq/bootsnaq1_buckyCI_$(base(10,(i-1)*5+1,2))-$(base(10,i*5,2))")""")
end
for (i in 1:20)
  println("""bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=$(seeds[i]), filename="snaq/bootsnaq1_raxmlboot_$(base(10,(i-1)*5+1,2))-$(base(10,i*5,2))")""")
end

# ssh darwin00
# cd private/concordance/quartetNetwork/phylonetworks/tutorial/data_results/n15.gamma0.30.20.2_n300/
# julia
using PhyloNetworks
using DataFrames
buckyDat = readtable("bucky-output/1_seqgen.CFs.csv");
net0b = readTopology("snaq/net0_bucky.out")
bootnet = bootsnaq(net0b, buckyDat, hmax=2, nrep=100, filename="snaq/bootsnaq1_buckyCI")
hbest = 2;

# tmux session snaq-n15, ssh'ed to darwin00
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=67068, filename="snaq/bootsnaq1_buckyCI_01-05")
# tmux session bootsnaq-n15, darwin00
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=73599, filename="snaq/bootsnaq1_buckyCI_06-10")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=67002, filename="snaq/bootsnaq1_buckyCI_11-15")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=84164, filename="snaq/bootsnaq1_buckyCI_16-20")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=76980, filename="snaq/bootsnaq1_buckyCI_21-25")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=21053, filename="snaq/bootsnaq1_buckyCI_26-30")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=16961, filename="snaq/bootsnaq1_buckyCI_31-35")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=2078, filename="snaq/bootsnaq1_buckyCI_36-40")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=81094, filename="snaq/bootsnaq1_buckyCI_41-45")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=742, filename="snaq/bootsnaq1_buckyCI_46-50")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=17629, filename="snaq/bootsnaq1_buckyCI_51-55")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=25349, filename="snaq/bootsnaq1_buckyCI_56-60")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=19313, filename="snaq/bootsnaq1_buckyCI_61-65")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=30581, filename="snaq/bootsnaq1_buckyCI_66-70")
# tmux session bootsnaq-n15-bucky, ssh'ed to darwin02
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=65470, filename="snaq/bootsnaq1_buckyCI_71-75")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=27223, filename="snaq/bootsnaq1_buckyCI_76-80")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=21735, filename="snaq/bootsnaq1_buckyCI_81-85")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=54970, filename="snaq/bootsnaq1_buckyCI_86-90")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=42626, filename="snaq/bootsnaq1_buckyCI_91-95")
bootnet = bootsnaq(net0b, buckyDat, hmax=hbest, nrep=5, seed=84682, filename="snaq/bootsnaq1_buckyCI_96-100")


# boostrap from raxml's bootstrap gene trees
# the list of bootstrap files was already used for astral
bootTrees = readBootstrapTrees("astral/BSlistfiles");
bootnet = bootsnaq(net0r, bootTrees, hmax=1, nrep=100, filename="snaq/bootsnaq1_raxmlboot")


# ssh darwin03
# cd private/concordance/quartetNetwork/phylonetworks/tutorial/data_results/n15.gamma0.30.20.2_n300/
# julia
using PhyloNetworks
bootTrees = readBootstrapTrees("astral/BSlistfiles");
net0r = readTopology("snaq/net0_raxml.out");
hbest = 2;

# tmux session bootsnaq-n15-bucky, ssh'ed to darwin02 (same as above)
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=67068, filename="snaq/bootsnaq1_raxmlboot_01-05")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=73599, filename="snaq/bootsnaq1_raxmlboot_06-10")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=67002, filename="snaq/bootsnaq1_raxmlboot_11-15")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=84164, filename="snaq/bootsnaq1_raxmlboot_16-20")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=76980, filename="snaq/bootsnaq1_raxmlboot_21-25")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=21053, filename="snaq/bootsnaq1_raxmlboot_26-30")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=16961, filename="snaq/bootsnaq1_raxmlboot_31-35")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=2078, filename="snaq/bootsnaq1_raxmlboot_36-40")
# tmux session bootsnaq-n15-raxml, ssh'ed to darwin03
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=81094, filename="snaq/bootsnaq1_raxmlboot_41-45")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=742, filename="snaq/bootsnaq1_raxmlboot_46-50")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=17629, filename="snaq/bootsnaq1_raxmlboot_51-55")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=25349, filename="snaq/bootsnaq1_raxmlboot_56-60")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=19313, filename="snaq/bootsnaq1_raxmlboot_61-65")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=30581, filename="snaq/bootsnaq1_raxmlboot_66-70")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=65470, filename="snaq/bootsnaq1_raxmlboot_71-75")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=27223, filename="snaq/bootsnaq1_raxmlboot_76-80")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=21735, filename="snaq/bootsnaq1_raxmlboot_81-85")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=54970, filename="snaq/bootsnaq1_raxmlboot_86-90")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=42626, filename="snaq/bootsnaq1_raxmlboot_91-95")
bootnet = bootsnaq(net0r, bootTrees, hmax=hbest, nrep=5, seed=84682, filename="snaq/bootsnaq1_raxmlboot_96-100")
