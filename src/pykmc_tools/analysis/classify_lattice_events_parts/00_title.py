# %% [markdown]
# # Lattice Event Classification — Cross-Simulation Analysis
#
# Loads all NiAlH_jea.eam reference tables from `100Ni` simulations,
# classifies events under 1.2 eV into lattice move types (1NN hop, 2NN hop,
# exchange, concerted), and extracts parameters for an on-lattice KMC model.
#
# Uses functions from `lattice_map_events.py` for event classification and
# lattice projection.
