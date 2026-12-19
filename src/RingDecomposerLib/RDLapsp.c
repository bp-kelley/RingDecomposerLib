/*
 * This file is part of the RingDecomposerLib, licensed
 * under BSD New license (see LICENSE in the root directory).
 * Copyright (c) 2016
 * University of Hamburg, ZBH - Center for Bioinformatics
 * Niek Andresen, Florian Flachsenberg, Matthias Rarey
 * 
 * Please cite:
 * 
 * Kolodzik, A.; Urbaczek, S.; Rarey, M.
 * Unique Ring Families: A Chemically Meaningful Description
 * of Molecular Ring Topologies.
 * J. Chem. Inf. Model., 2012, 52 (8), pp 2013-2021
 * 
 * Flachsenberg, F.; Andresen, N.; Rarey, M.
 * RingDecomposerLib: An Open-Source Implementation of
 * Unique Ring Families and Other Cycle Bases.
 * J. Chem. Inf. Model., 2017, 57 (2), pp 122-126
 */

#include "RDLapsp.h"

#include <stdlib.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>

#include "RDLmem.h"

#include "RDLgraph.h"
#include "RDLutility.h"

static void RDL_initializeSPathInfo(RDL_sPathInfo *info, RDL_graph *gra)
{
  const unsigned V = gra->V;

  info->pred = RDL_alloc2DUIntArray(V, V);
  info->dist = RDL_alloc2DUIntArray(V, V);
  info->reachable = RDL_alloc2DCharBlock(V, V);

  info->V = V;
  /* filled by RDL_findCycleFams */
  info->dPaths = malloc(V * sizeof(*info->dPaths));
  memset(info->dPaths, 0, V * sizeof(*info->dPaths));
}

static void RDL_findpaths(RDL_sPathInfo *spi, RDL_graph *gra)
{
  const unsigned V = gra->V;
  unsigned i,j,w,adj,run,deg_w,dist_w1;
  unsigned q_head, q_nextfree;
  unsigned *dist, *pred;
  char *reachable;
  const RDL_edge *adj_w;
  char *visited = malloc(V * sizeof(*visited));
  unsigned *queue = malloc(V * sizeof(*queue));
  /*
   * position of each vertex in the ordering used by Vismara's algorithm:
   * j precedes i if deg(j) < deg(i) or deg(j) == deg(i) and j < i
   */
  unsigned *rank = malloc(V * sizeof(*rank));
  unsigned *count = malloc((V + 1) * sizeof(*count));

  /* counting sort by degree (stable, so ties are ordered by index) */
  memset(count, 0, (V + 1) * sizeof(*count));
  for(i=0; i<V; ++i)
  {
    ++count[gra->degree[i] < V ? gra->degree[i] : V];
  }
  for(i=0, w=0; i<=V; ++i)
  {
    j = count[i];
    count[i] = w;
    w += j;
  }
  for(i=0; i<V; ++i)
  {
    rank[i] = count[gra->degree[i] < V ? gra->degree[i] : V]++;
  }

  for(run=1; run<3; ++run) /*2 run throughs to get Vr correct*/
  {
    for(i=0; i<V; ++i)
    {
      dist = spi->dist[i];
      pred = spi->pred[i];
      reachable = spi->reachable[i];
      /*initialization*/
      if(run==1)
      {
        memset(dist, 0xff, V * sizeof(*dist)); /* UINT_MAX */
        memset(pred, 0xff, V * sizeof(*pred)); /* UINT_MAX */
        memset(reachable, 0, V * sizeof(*reachable));
      }
      memset(visited, 0, V * sizeof(*visited));
      dist[i] = 0;
      pred[i] = i;
      visited[i] = 1;
      q_head = 0;
      q_nextfree = 0;
      queue[q_nextfree++] = i; /*enqueue*/

      if(run==1)
      {
        /* BFS restricted to the vertices preceding i in the ordering */
        while(q_head < q_nextfree)
        {
          w = queue[q_head++]; /*dequeue*/
          adj_w = gra->adjList[w];
          deg_w = gra->degree[w];
          dist_w1 = dist[w] + 1;
          for(adj=0; adj<deg_w; ++adj) /*for each node adj to w*/
          {
            j = adj_w[adj][0];
            if(rank[j] < rank[i] && !visited[j])
            {
              /*predecessor of j on a shortest path from i to j*/
              pred[j] = w;
              dist[j] = dist_w1;
              visited[j] = 1;
              queue[q_nextfree++] = j; /*enqueue*/
              reachable[j] = 1;
            }
          }
        }
      }
      else
      {
        /*
         * unrestricted BFS: if a distance gets shorter the vertex is not
         * in Vr; if it stays the same pred is kept, so the shortest path
         * follows the ordering
         */
        while(q_head < q_nextfree)
        {
          w = queue[q_head++]; /*dequeue*/
          adj_w = gra->adjList[w];
          deg_w = gra->degree[w];
          dist_w1 = dist[w] + 1;
          for(adj=0; adj<deg_w; ++adj) /*for each node adj to w*/
          {
            j = adj_w[adj][0];
            if(!visited[j])
            {
              if(dist_w1 < dist[j])
              {
                reachable[j] = 0;
                pred[j] = w;
                dist[j] = dist_w1;
              }
              visited[j] = 1;
              queue[q_nextfree++] = j; /*enqueue*/
            }
          }
        }
      }
    }
  }

  free(count);
  free(rank);
  free(visited);
  free(queue);
}

RDL_sPathInfo *RDL_AllPairsShortestPaths(RDL_graph *gra)
{
  RDL_sPathInfo *info = malloc(sizeof(*info));

  RDL_initializeSPathInfo(info, gra);
  RDL_findpaths(info, gra);

  return info;
}

void RDL_deleteAPSP(RDL_sPathInfo *info, unsigned V)
{
  unsigned i;
  RDL_delete2DUIntArray(info->pred, V);
  RDL_delete2DUIntArray(info->dist, V);
  RDL_delete2DCharBlock(info->reachable);
  for(i=0; i<V; ++i)
  {
    free(info->dPaths[i]);
  }
  free(info->dPaths);
  free(info);
}
