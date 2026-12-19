# Performance changes

This branch speeds up RingDecomposerLib v1.1.3_rdkit, mainly for the small
graphs (molecules) that RDKit passes in. Results are unchanged: the
validation tests (`src/Test`, `test/*.dimacs`) pass and give the same output
as the unmodified library.

## Data structures and algorithms

- `RDL_graph`: degrees, adjacency list pointers and room for 4 neighbors
  per vertex are part of the graph's allocation; the edge array is
  contiguous.
- Shortest path graphs (`dPaths`) are stored in compressed sparse row form
  (`RDL_DPATH_DEGREE`, `RDL_DPATH_NBR`) and built per root vertex.
- `pred`/`dist`/`reachable` matrices are single allocations.
- All pairs shortest paths: precomputed vertex order, no per-row
  allocations or re-initialisation loops.
- Tarjan: plain arrays instead of `RDL_stack`, edge ids read from the
  adjacency list, BCC mappings allocated once with their final size.
- `RDL_pathsShareOnlyStart`: walks the two paths with a stamp array
  instead of allocating and scanning two arrays of size |V| per call.

## API additions

- `RDL_getEdgeIdsForURF` (and `RDL_HAS_GET_EDGE_IDS_FOR_URF`): the edges of
  a URF as the ids returned by `RDL_addUEdge`.
