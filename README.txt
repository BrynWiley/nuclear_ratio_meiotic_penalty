The files here are the derivations, simulation code, and simulation results for ****(2027). All code is authored by **** ****.

derivations.nb is a Mathmematica file containing supplementary mathematical derivations for results found in ****(2027). This file also contains code for certain numerical results.

The linked_sim folder contains the simulation code and simulation results required for Figure (3) in the main text. Simulations are written in R, and were run on Compute Canada servers. The folder sim_results contains the raw simulation results, which were concatenated to form the linked_sim_results.csv file which represents the combined simulation results. All simulations were run by running the sim.R file contained within.

The unlinked_sim folder contains the simulation code and simulation results required for Figure (5) in the main text. Simulations were written in R and C++ (sim.R and nextgen.cpp files respectively). Running sim.R will provide the unlinked_sim_results.csv file, which provides the data used to generate Figure (5). The derivations.nb file also writes the diff_pred.csv file here, which represents numeric predictions.

The mathematica_sim_data folder contains numeric predictions required for Figure (4) in the main text. Code can be found in the derivations.nb file. 

The analysis.R file contains all code required to make all figures found in the main text. It uses data only from the aforementioned folders.

The figs folder contains the produced figures.