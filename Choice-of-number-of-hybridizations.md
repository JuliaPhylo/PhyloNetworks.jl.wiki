If you did not attend Part I, open Julia, and type:
```julia
using PhyloNetworks
using DataFrames
using Gadfly
```

Model selection tools are necessary to estimate the number of
hybridizations (h). We use the log pseudolikelihood profile with h. A
sharp improvement is expected until h reaches the best value and a
slower, linear improvement thereafter.

The negative log pseudolikelihood score is an attribute of the network object:
`net.loglik`. The lower the better.

<br><img src="screenshots/baseline.png" width="403">

<br><img src="screenshots/n6.png" width="403">

Next: perform and summarize a
[bootstrap](https://github.com/crsl4/PhyloNetworks.jl/wiki/Bootstrap-analysis) analysis