/*
 * This file is part of the RingDecomposerLib, licensed
 * under BSD New license (see LICENSE in the root directory).
 *
 * Pooled allocation for RingDecomposerLib (RDKit addition), see RDLmem.h
 */

#define RDL_MEM_IMPLEMENTATION
#include "RDLmem.h"

#include <stdint.h>
#include <string.h>

#if defined(_MSC_VER)
#define RDL_THREAD_LOCAL __declspec(thread)
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && \
    !defined(__STDC_NO_THREADS__)
#define RDL_THREAD_LOCAL _Thread_local
#else
#define RDL_THREAD_LOCAL __thread
#endif

/*
 * size classes: multiples of 16 bytes up to 512 bytes (classes 0..31),
 * then four classes per power of two up to RDL_HUGE_LIMIT. Larger blocks
 * are separate system allocations ("huge" blocks) that are released when
 * freed.
 */
#define RDL_NOF_SMALL_CLASSES 32
#define RDL_SMALL_LIMIT 512
#define RDL_SMALL_LIMIT_LOG2 9
#define RDL_HUGE_LIMIT_LOG2 15
#define RDL_HUGE_LIMIT ((size_t)1 << RDL_HUGE_LIMIT_LOG2)
#define RDL_NOF_CLASSES \
  (RDL_NOF_SMALL_CLASSES + 4 * (RDL_HUGE_LIMIT_LOG2 - RDL_SMALL_LIMIT_LOG2))
#define RDL_HUGE_CLASS ((size_t)-1)

/*
 * The pool lives as long as the ring information of a molecule, so the unused
 * tail of the last chunk is kept around: chunks grow slowly (each new chunk is
 * a quarter of what the pool already holds, at least RDL_INITIAL_CHUNK).
 */
#define RDL_INITIAL_CHUNK 4096
#define RDL_MAX_CHUNK ((size_t)1 << 18)

/* every block is preceded by its class in the size_t right before it */
typedef struct RDL_smallHeader {
  size_t pad;
  size_t cls;
} RDL_smallHeader;

typedef struct RDL_hugeHeader {
  struct RDL_hugeHeader *prev;
  struct RDL_hugeHeader *next;
  size_t cap;
  size_t cls;
} RDL_hugeHeader;

typedef struct RDL_chunk {
  struct RDL_chunk *next;
  size_t pad;
} RDL_chunk;

struct RDL_pool {
  char *cur;
  char *end;
  RDL_chunk *chunks;
  RDL_hugeHeader *huge;
  size_t reserved;
  void *free_lists[RDL_NOF_CLASSES];
  /* followed by the initial chunk */
};

static RDL_THREAD_LOCAL RDL_pool *RDL_current_pool = NULL;

RDL_pool *RDL_pool_new(void)
{
#ifdef RDL_DISABLE_POOL
  /* use the system allocator for everything (e.g. for memory checkers) */
  return NULL;
#else
  RDL_pool *pool = malloc(sizeof(*pool) + RDL_INITIAL_CHUNK);
  if (!pool) {
    return NULL;
  }
  memset(pool, 0, sizeof(*pool));
  pool->cur = (char *)(pool + 1);
  pool->end = pool->cur + RDL_INITIAL_CHUNK;
  pool->reserved = RDL_INITIAL_CHUNK;
  return pool;
#endif
}

void RDL_pool_delete(RDL_pool *pool)
{
  RDL_chunk *chunk, *next_chunk;
  RDL_hugeHeader *huge, *next_huge;

  if (!pool) {
    return;
  }
  if (RDL_current_pool == pool) {
    RDL_current_pool = NULL;
  }
  for (chunk = pool->chunks; chunk; chunk = next_chunk) {
    next_chunk = chunk->next;
    free(chunk);
  }
  for (huge = pool->huge; huge; huge = next_huge) {
    next_huge = huge->next;
    free(huge);
  }
  free(pool);
}

RDL_pool *RDL_pool_activate(RDL_pool *pool)
{
  RDL_pool *previous = RDL_current_pool;
  RDL_current_pool = pool;
  return previous;
}

static size_t RDL_classForSize(size_t size)
{
  unsigned p;
  size_t k;
  if (size <= RDL_SMALL_LIMIT) {
    return size ? (size - 1) >> 4 : 0;
  }
  /* 2^p < size <= 2^(p+1), split into four classes of 2^(p-2) */
  p = RDL_SMALL_LIMIT_LOG2;
  while (((size_t)2 << p) < size) {
    ++p;
  }
  k = (size - 1 - ((size_t)1 << p)) >> (p - 2);
  return RDL_NOF_SMALL_CLASSES + 4 * (p - RDL_SMALL_LIMIT_LOG2) + k;
}

static size_t RDL_capacityForClass(size_t cls)
{
  size_t i, p, k;
  if (cls < RDL_NOF_SMALL_CLASSES) {
    return (cls + 1) << 4;
  }
  i = cls - RDL_NOF_SMALL_CLASSES;
  p = RDL_SMALL_LIMIT_LOG2 + i / 4;
  k = i % 4;
  return ((size_t)1 << p) + (k + 1) * ((size_t)1 << (p - 2));
}

static void *RDL_hugeAlloc(RDL_pool *pool, size_t size)
{
  RDL_hugeHeader *h = malloc(sizeof(*h) + size);
  if (!h) {
    return NULL;
  }
  h->cap = size;
  h->cls = RDL_HUGE_CLASS;
  h->prev = NULL;
  h->next = pool->huge;
  if (pool->huge) {
    pool->huge->prev = h;
  }
  pool->huge = h;
  return h + 1;
}

static void RDL_hugeUnlink(RDL_pool *pool, RDL_hugeHeader *h)
{
  if (h->prev) {
    h->prev->next = h->next;
  }
  else {
    pool->huge = h->next;
  }
  if (h->next) {
    h->next->prev = h->prev;
  }
}

static void *RDL_poolAlloc(RDL_pool *pool, size_t size)
{
  size_t cls, cap, needed, chunk_size;
  RDL_smallHeader *h;
  RDL_chunk *chunk;
  void *block;

  if (size > RDL_HUGE_LIMIT) {
    return RDL_hugeAlloc(pool, size);
  }

  cls = RDL_classForSize(size);
  block = pool->free_lists[cls];
  if (block) {
    pool->free_lists[cls] = *(void **)block;
    return block;
  }

  cap = RDL_capacityForClass(cls);
  needed = sizeof(RDL_smallHeader) + cap;
  if ((size_t)(pool->end - pool->cur) < needed) {
    chunk_size = pool->reserved / 4;
    if (chunk_size < RDL_INITIAL_CHUNK) {
      chunk_size = RDL_INITIAL_CHUNK;
    }
    else if (chunk_size > RDL_MAX_CHUNK) {
      chunk_size = RDL_MAX_CHUNK;
    }
    if (chunk_size < needed) {
      chunk_size = needed;
    }
    chunk = malloc(sizeof(*chunk) + chunk_size);
    if (!chunk) {
      return NULL;
    }
    chunk->next = pool->chunks;
    pool->chunks = chunk;
    pool->cur = (char *)(chunk + 1);
    pool->end = pool->cur + chunk_size;
    pool->reserved += chunk_size;
  }
  h = (RDL_smallHeader *)pool->cur;
  pool->cur += needed;
  h->cls = cls;
  return h + 1;
}

static void RDL_poolFree(RDL_pool *pool, void *ptr)
{
  size_t cls = ((size_t *)ptr)[-1];
  if (cls == RDL_HUGE_CLASS) {
    RDL_hugeHeader *h = (RDL_hugeHeader *)ptr - 1;
    RDL_hugeUnlink(pool, h);
    free(h);
    return;
  }
  *(void **)ptr = pool->free_lists[cls];
  pool->free_lists[cls] = ptr;
}

void *RDL_mem_alloc(size_t size)
{
  RDL_pool *pool = RDL_current_pool;
  if (!pool) {
    return malloc(size);
  }
  return RDL_poolAlloc(pool, size);
}

void RDL_mem_free(void *ptr)
{
  RDL_pool *pool = RDL_current_pool;
  if (!pool) {
    free(ptr);
    return;
  }
  if (ptr) {
    RDL_poolFree(pool, ptr);
  }
}

void *RDL_mem_realloc(void *ptr, size_t size)
{
  RDL_pool *pool = RDL_current_pool;
  size_t cls, cap;
  void *new_ptr;

  if (!pool) {
    return realloc(ptr, size);
  }
  if (!ptr) {
    return RDL_poolAlloc(pool, size);
  }

  cls = ((size_t *)ptr)[-1];
  if (cls == RDL_HUGE_CLASS) {
    RDL_hugeHeader *h = (RDL_hugeHeader *)ptr - 1;
    RDL_hugeHeader *new_h;
    if (size <= h->cap) {
      return ptr;
    }
    RDL_hugeUnlink(pool, h);
    new_h = realloc(h, sizeof(*h) + size);
    if (!new_h) {
      /* keep the old block owned by the pool */
      h->prev = NULL;
      h->next = pool->huge;
      if (pool->huge) {
        pool->huge->prev = h;
      }
      pool->huge = h;
      return NULL;
    }
    new_h->cap = size;
    new_h->prev = NULL;
    new_h->next = pool->huge;
    if (pool->huge) {
      pool->huge->prev = new_h;
    }
    pool->huge = new_h;
    return new_h + 1;
  }

  cap = RDL_capacityForClass(cls);
  if (size <= cap) {
    return ptr;
  }
  new_ptr = RDL_poolAlloc(pool, size);
  if (!new_ptr) {
    return NULL;
  }
  memcpy(new_ptr, ptr, cap);
  RDL_poolFree(pool, ptr);
  return new_ptr;
}
