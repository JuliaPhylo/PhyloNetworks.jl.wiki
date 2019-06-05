
Model selection tools are necessary to estimate the number of
hybridizations (h). We use the log pseudolikelihood profile with h. A
sharp improvement is expected until h reaches the best value and a
slower, linear improvement thereafter.

Unfortunately, there is no clear-cut criterion to determine what constitutes
a large and 'significant' improvement in the pseudolikelihood score.
Even with a regular likelihood, AIC and BIC are not quite appropriate, because
they are not meant to accommodate the exploding number of models when h gets
bigger (the network space grows very fast).
That being said, the pattern of score improvement can be used heuristically.

The negative log pseudolikelihood score is an attribute of the network object:
`net.loglik`. The lower the better.

```julia
scores = [net0.loglik, net1.loglik, net2.loglik]
using RCall
R"pdf"("score-vs-h.pdf", width=4, height=4);
R"plot"(x=0:2, y=scores, type="b", xlab="number of hybridizations h",
        ylab="network score");
R"dev.off"();
```

Below are examples from 2 different data sets.

<br><img src="screenshots/baseline.png" width="403">

<br><img src="screenshots/n6.png" width="403">

Next: perform and summarize a
[bootstrap](https://github.com/crsl4/PhyloNetworks.jl/wiki/Bootstrap-analysis) analysis