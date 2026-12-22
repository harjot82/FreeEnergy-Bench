"""Synthetic math checks only; no simulation or benchmark results."""
from freeenergy import stride_indices,combine_legs
import numpy as np
assert stride_indices(100,2.4,10).size==10
assert np.all(np.diff(stride_indices(100,2.4,10))>=3)
v=dict(benzene_coul=1.,benzene_vdw=-.1,lysozyme_complex=21.,lysozyme_ligand=7.)
e={k:.2 for k in v}
z=combine_legs(v,e)
assert np.isclose(z["benzene_hydration"][0],-.9)
assert np.isclose(z["lysozyme_uncorrected_cycle"][0],-14.)
assert np.isclose(z["benzene_hydration"][1],np.sqrt(.08))
print("PASS: synthetic cycle/stride checks only")
