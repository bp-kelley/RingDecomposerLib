/*
 * This file is part of the RingDecomposerLib, licensed
 * under BSD New license (see LICENSE in the root directory).
 *
 * Pooled allocation for RingDecomposerLib (RDKit addition).
 *
 * Every graph created with RDL_initNewGraph owns a pool. While a public
 * entry point that builds internal data (RDL_addUEdge, RDL_calculate) runs,
 * that pool is the thread's "current" pool and all malloc/realloc/free calls
 * made by the library are served from it. Freed blocks go onto per-size free
 * lists and are reused within the same pool. Everything is released at once
 * when the graph (or the RDL_data that owns it) is deleted.
 *
 * Memory handed back to the user (cycles, node/edge arrays, iterators) is
 * allocated while no pool is current, so it comes from the system allocator
 * and can be released with free() as before.
 */

#ifndef RDL_MEM_H
#define RDL_MEM_H

#include <stddef.h>
#include <stdlib.h>

typedef struct RDL_pool RDL_pool;

RDL_pool *RDL_pool_new(void);
void RDL_pool_delete(RDL_pool *pool);

/* makes pool the current pool for this thread, returns the previous one */
RDL_pool *RDL_pool_activate(RDL_pool *pool);

void *RDL_mem_alloc(size_t size);
void *RDL_mem_realloc(void *ptr, size_t size);
void RDL_mem_free(void *ptr);

/* route the library's allocations through the pool (not in RDLmem.c) */
#ifndef RDL_MEM_IMPLEMENTATION
#undef malloc
#undef realloc
#undef free
#define malloc(s) RDL_mem_alloc(s)
#define realloc(p, s) RDL_mem_realloc((p), (s))
#define free(p) RDL_mem_free(p)
#endif

#endif
