# Performance changes

This branch speeds up RingDecomposerLib v1.1.3_rdkit, mainly for the small
graphs (molecules) that RDKit passes in. Results are unchanged: the
validation tests (`src/Test`, `test/*.dimacs`) pass and give the same output
as the unmodified library.

## Memory pool (`RDLmem.h`, `RDLmem.c`)

Graphs created with `RDL_initNewGraph` own a memory pool. `RDL_addUEdge`
and `RDL_calculate` make it the thread's current pool, and the library's
`malloc`/`realloc`/`free` calls are redirected to it (size-class free lists
inside chunks, large blocks allocated separately). `RDL_deleteData` and
`RDL_deleteGraph` release the whole pool at once. Memory returned to the
caller (cycles, node and edge arrays, iterators) is allocated outside the
pool and is still released with `free()`.

Compile with `RDL_DISABLE_POOL` to use the system allocator everywhere
(useful with memory checkers).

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
