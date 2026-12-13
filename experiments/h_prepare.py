"""Fill the first-use caches once, before any array job.

    python h_prepare.py [--graphs]

Many array tasks starting at once would otherwise each compute and write the same caches: cache/BUILD.txt and
results/BUILD.txt (data.check_build), the molecule features cache/molfeat_fp1024.parquet (data.mol_features), the
Butina clusters cache/cluster_butina60_flat.parquet (h_splits.cluster_groups) and, with --graphs, the D-MPNN graphs
(gnn.Molecules; needs torch). The writes are atomic (data.write_atomic), so a race no longer
corrupts a file, but parallel tasks would still all do the work. Run on the login node of the cluster, in the experiments folder,
after the data and the code are there and before the first sbatch; run it again after any change of the build.
c_prepare.py also fills the molecule features of the earlier datasets.
"""
import sys
import time

import h_splits
from data import CACHE, design, load

t0 = time.time()
d = load()                                                   # writes BUILD.txt
X = design(d, ("mol",))                                      # molecule features of every structure of the build
print(f"{len(d)} rows, {d.isomeric_SMILES.nunique()} structures ({d.flat_SMILES.nunique()} without stereo marks), "
      f"molecule features ok ({time.time() - t0:.0f} s)")
g = h_splits.cluster_groups(d)
print(f"Butina clusters: {len(set(g))} groups ({time.time() - t0:.0f} s)")
if "--graphs" in sys.argv:
    import gnn
    m = gnn.Molecules(d, graphs=True)
    print(f"graphs of {len(m.smiles)} parent structures ({time.time() - t0:.0f} s)")
print("caches in", CACHE)
