This is the code used to simulate the spread of three non-native species in Germany and Europe as described in the paper Laeseke et al. (in preparation).

[function] files contain the code for the main spread function and helper functions for preparatory work to run the simulations.

SDM files contain the code to build the species distribution models which are then used later in the simulation to assess establishment and natural spread.

Actual spread simulation is in the "spread simulation" files with the respective names for the three species. Senecio inaequidens runs fastest, followed by Tapinoma magnum and Myocastor coypus.

For parametrization of the model parameters use the "parameter estimation" files for the respective species. Parameter estimation can take several days.

To assess whether the simulation captures temporal patterns correctly, use the "temporal resolution analysis" files.
