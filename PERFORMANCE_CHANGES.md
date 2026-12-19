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
