# Matrix sources

The input files, obtained separately, are unchanged Matrix Market tarballs from the University of Florida mirror of the SuiteSparse Matrix Collection. We used the square matrix named after the archive, excluding coordinate or node-name tables. No identifiers other than integer row indices enter the experiment. The gzip result record retains each SHA-256 digest. Cite Timothy Davis and Yifan Hu, “The University of Florida Sparse Matrix Collection,” ACM TOMS (2011), and the source acknowledgments in each original matrix header. [Collection](https://sparse.tamu.edu/) · [Collection article](https://doi.org/10.1145/2049662.2049663)

| File | Collection entry | Original archive |
|---|---|---|
| 1138_bus.tar.gz | [HB/1138_bus](https://sparse.tamu.edu/HB/1138_bus) | [Download](https://www.cise.ufl.edu/research/sparse/MM/HB/1138_bus.tar.gz) |
| USAir97.tar.gz | [Pajek/USAir97](https://sparse.tamu.edu/Pajek/USAir97) | [Download](https://www.cise.ufl.edu/research/sparse/MM/Pajek/USAir97.tar.gz) |
| bcsstk18.tar.gz | [HB/bcsstk18](https://sparse.tamu.edu/HB/bcsstk18) | [Download](https://www.cise.ufl.edu/research/sparse/MM/HB/bcsstk18.tar.gz) |
| ca-GrQc.tar.gz | [SNAP/ca-GrQc](https://sparse.tamu.edu/SNAP/ca-GrQc) | [Download](https://www.cise.ufl.edu/research/sparse/MM/SNAP/ca-GrQc.tar.gz) |

## Redistribution boundary

The third-party archives are not distributed in this repository. The available source notice identifies provenance but does not supply an explicit redistribution license for each matrix. Run `python fetch_inputs.py` from the repository root to obtain the official archives and verify their archived SHA-256 digests. The download script preserves each archive and its original source headers without modification. Consult the collection and original contributors for the terms governing their materials. This repository does not grant additional rights in those inputs.
