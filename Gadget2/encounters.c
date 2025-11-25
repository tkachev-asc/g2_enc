/* encounters.c
 * Simple encounter logger for Gadget-2
 * Records unique close DM-DM pairs per snapshot interval.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include <stdint.h>

#include "allvars.h"
#include "proto.h"
#include <math.h>

#ifdef ENCOUNTER_LOGGER

/* simple open-addressing hash table for uint64_t pair keys */
static uint64_t *pair_table = NULL;
static size_t pair_table_size = 0;
static size_t pair_table_count = 0;

static int pair_table_init(size_t nelem)
{
  size_t sz = 1;
  while(sz < nelem * 2) sz <<= 1;
  pair_table = calloc(sz, sizeof(uint64_t));
  if(!pair_table) return -1;
  pair_table_size = sz;
  pair_table_count = 0;
  return 0;
}

static void pair_table_free(void)
{
  free(pair_table);
  pair_table = NULL;
  pair_table_size = pair_table_count = 0;
}

static int pair_table_contains(uint64_t key)
{
  size_t mask = pair_table_size - 1;
  size_t i = (key * 11400714819323198485ull) & mask;
  for(;;) {
    uint64_t v = pair_table[i];
    if(v == 0) return 0;
    if(v == key) return 1;
    i = (i + 1) & mask;
  }
}

static int pair_table_insert(uint64_t key)
{
  if(pair_table_count * 2 >= pair_table_size) {
    /* grow */
    size_t newsize = pair_table_size ? pair_table_size<<1 : 1024;
    uint64_t *old = pair_table;
    size_t oldsize = pair_table_size;
    pair_table = calloc(newsize, sizeof(uint64_t));
    if(!pair_table) { pair_table = old; return -1; }
    pair_table_size = newsize;
    /* reinsert */
    for(size_t j=0;j<oldsize;j++){
      uint64_t v = old[j];
      if(v){
        size_t mask = pair_table_size - 1;
        size_t i = (v * 11400714819323198485ull) & mask;
        while(pair_table[i]) i = (i+1)&mask;
        pair_table[i] = v;
      }
    }
    free(old);
  }
  size_t mask = pair_table_size - 1;
  size_t i = (key * 11400714819323198485ull) & mask;
  for(;;){
    if(pair_table[i] == 0){ pair_table[i] = key; pair_table_count++; return 1; }
    if(pair_table[i] == key) return 0;
    i = (i+1)&mask;
  }
}

void Encounters_Init(void)
{
  /* allocate small initial table */
  pair_table_init(1024);
}

void Encounters_BeginInterval(void)
{
  /* reset per-particle accumulators */
  for(int i=0;i<NumPart;i++){
    P[i].encounter_count = 0;
    P[i].last_mid_and_relv[0] = P[i].last_mid_and_relv[1] = P[i].last_mid_and_relv[2] = 0.0f;
    P[i].last_mid_and_relv[3] = P[i].last_mid_and_relv[4] = 0.0f;
    P[i].last_step_tag = -1;
  }
  /* clear dedup table */
  if(pair_table) memset(pair_table, 0, pair_table_size * sizeof(uint64_t));
  pair_table_count = 0;
}

void Encounters_MaybeRegister(int i, int j, double dx, double dy, double dz)
{
  if(i == j) return;

  /* create ordered pair key from particle IDs (use 64-bit) */
#ifdef LONGIDS
  uint64_t id1 = P[i].ID;
  uint64_t id2 = P[j].ID;
#else
  uint64_t id1 = (uint32_t) P[i].ID;
  uint64_t id2 = (uint32_t) P[j].ID;
#endif
  uint64_t idmin = id1 < id2 ? id1 : id2;
  uint64_t idmax = id1 < id2 ? id2 : id1;
  if(idmin == 0) idmin = 1; /* avoid zero key */
  uint64_t key = (idmin << 32) | (idmax & 0xffffffffull);

  if(pair_table_contains(key)) return;
  if(pair_table_insert(key) <= 0) return;

  /* register for both local particles if they are local indexes (we were called only for local-local) */
  /* increment encounter counts and store last mid and relative velocity */
  double midx = 0.5 * (P[i].Pos[0] + P[j].Pos[0]);
  double midy = 0.5 * (P[i].Pos[1] + P[j].Pos[1]);
  double midz = 0.5 * (P[i].Pos[2] + P[j].Pos[2]);

  float dvx = (float)(P[j].Vel[0] - P[i].Vel[0]);
  float dvy = (float)(P[j].Vel[1] - P[i].Vel[1]);
  float dvz = (float)(P[j].Vel[2] - P[i].Vel[2]);

  /* compute dv norm and cosine of angle between dr (dx,dy,dz) and dv */
  double ndv = sqrt((double)dvx*(double)dvx + (double)dvy*(double)dvy + (double)dvz*(double)dvz);
  double ndr = sqrt(dx*dx + dy*dy + dz*dz);
  double dot = (double)dvx * dx + (double)dvy * dy + (double)dvz * dz;
  float dv_norm = (float)ndv;
  float cos_theta = 0.0f;
  if(ndv > 0.0 && ndr > 0.0) cos_theta = (float)(dot / (ndv * ndr));

  /* for particle i */
  P[i].encounter_count++;
  P[i].last_mid_and_relv[0] = (float)midx;
  P[i].last_mid_and_relv[1] = (float)midy;
  P[i].last_mid_and_relv[2] = (float)midz;
  P[i].last_mid_and_relv[3] = dv_norm;
  P[i].last_mid_and_relv[4] = cos_theta;

  /* for particle j, relative velocity inverted (Vel[i]-Vel[j]) */
  P[j].encounter_count++;
  P[j].last_mid_and_relv[0] = (float)midx;
  P[j].last_mid_and_relv[1] = (float)midy;
  P[j].last_mid_and_relv[2] = (float)midz;
  /* dv norm is same, cosine flips sign for reversed dv */
  P[j].last_mid_and_relv[3] = dv_norm;
  P[j].last_mid_and_relv[4] = -cos_theta;
}

void Encounters_DumpAndReset(int snapnum)
{
  /* gather per-particle data to root and write a simple binary file
  /* Format per particle with count>0: [floats]
   * We'll write: float midx, midy, midz, dv_norm, cos_theta, uint32 count
   */
  int local_n = NumPart;
  /* prepare buffers of sizes: for each local particle a record of 6 values (5 floats + count) */
  int recsize = 5 * sizeof(float) + sizeof(uint32_t);
  unsigned char *sendbuf = malloc(local_n * recsize);
  if(!sendbuf) return;
  unsigned char *s = sendbuf;
  for(int i=0;i<local_n;i++){
    uint32_t cnt = P[i].encounter_count;
    memcpy(s, P[i].last_mid_and_relv, 5 * sizeof(float)); s += 5 * sizeof(float);
    memcpy(s, &cnt, sizeof(uint32_t)); s += sizeof(uint32_t);
  }

  int *recvcounts = NULL;
  int *displs = NULL;
  if(ThisTask == 0){ recvcounts = malloc(NTask * sizeof(int)); displs = malloc(NTask * sizeof(int)); }

  int mybytes = local_n * recsize;
  MPI_Gather(&mybytes, 1, MPI_INT, recvcounts, 1, MPI_INT, 0, MPI_COMM_WORLD);

  unsigned char *recvbuf = NULL;
  int totbytes = 0;
  if(ThisTask == 0){ for(int t=0;t<NTask;t++){ displs[t]=totbytes; totbytes += recvcounts[t]; } recvbuf = malloc(totbytes); }

  MPI_Gatherv(sendbuf, mybytes, MPI_BYTE, recvbuf, recvcounts, displs, MPI_BYTE, 0, MPI_COMM_WORLD);

  if(ThisTask == 0){
    char fname[256];
    sprintf(fname, "%sencounters_%d.bin", All.OutputDir, snapnum);
    FILE *fd = fopen(fname, "wb");
    if(fd){
      /* iterate over gathered blocks and write only particles with count>0 */
      unsigned char *ptr = recvbuf;
      for(int t=0;t<NTask;t++){
        int nloc = recvcounts[t] / recsize;
        for(int j=0;j<nloc;j++){
          float mid5[5]; uint32_t cnt;
          memcpy(mid5, ptr, 5*sizeof(float)); ptr += 5*sizeof(float);
          memcpy(&cnt, ptr, sizeof(uint32_t)); ptr += sizeof(uint32_t);
          if(cnt>0){ fwrite(mid5, sizeof(float), 5, fd); fwrite(&cnt, sizeof(uint32_t), 1, fd); }
        }
      }
      fclose(fd);
    }
  }

  free(sendbuf);
  if(recvcounts) free(recvcounts);
  if(displs) free(displs);
  if(recvbuf) free(recvbuf);

  /* reset local accumulators and clear dedup table for next interval */
  Encounters_BeginInterval();
}

void Encounters_UpdateRadiusAtTime(void)
{
  if(All.CollisionRadiusPhys <= 0) { All.CollisionRadiusComov = 0; return; }
  if(All.ComovingIntegrationOn)
    All.CollisionRadiusComov = All.CollisionRadiusPhys / All.Time;
  else
    All.CollisionRadiusComov = All.CollisionRadiusPhys;
}

#endif /* ENCOUNTER_LOGGER */
