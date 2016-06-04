general instructions [here](https://github.com/crsl4/PhyloNetworks.jl/blob/master/README.md)

To change the directory used by julia in a session, say to a folder named
"tutorial" in your "Desktop", you have 2 options.

- quit your session, navigate to the directory and restart julia there.
- or change the working directory within your Julia session like this

        homedir()  # just to show the command homedir() to extract the path to your home directory
        cd("$(homedir())/Desktop/tutorial") # changes the working directory
        pwd()      # just to check: print working directory