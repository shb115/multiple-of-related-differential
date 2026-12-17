/* Paired replication of Table 9. Offline, synthetic five-round trials only.
 * Reuse the seed, input order and output fields of cp_nz012f.c. Check ALL
 * equal words on each diagonal, including the pairs tested by cp_nz2.c.
 * The first 12 fields of each T line must match the old log exactly.
 * Usage: ./cp_table9_four s2633 0 1000   (group, first trial, trial count).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
#include "aes.h"
#include "../common/rmd_aesni.h"

typedef struct { const char *name; int m, side, trials; } Group;
static const Group groups[] = {
    {"s2605",8390,91,300}, {"s2633",9153,96,1000}, {"s2671",10551,102,300},
    {"s2702",11664,108,300}, {"s2720",12515,111,300}, {"s2760",14366,119,300},
    {"s2780",15198,124,300}, {"s2800",16384,128,300}, {"s2830",18133,135,300}
};
static uint64_t rng;
static uint64_t xr(void) { rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static uint8_t v0[18133], v10[18133], p5[256], p15[256];
static uint16_t pool[65536];
static int nboth[18133];
static void shuffle(uint8_t *p){
    for(int i=0;i<256;i++) p[i]=(uint8_t)i;
    for(int i=255;i>0;i--){
        int r=xr()%(i+1); uint8_t z=p[i]; p[i]=p[r]; p[r]=z;
    }
}
static uint64_t sample(int t,int m,uint8_t key[16],uint8_t bp[16]){
    rng = 42ULL ^ (0x9E3779B97F4A7C15ULL*(uint64_t)(t+1));
    for(int i=0;i<16;i++){ key[i]=(uint8_t)xr(); bp[i]=(uint8_t)xr(); }
    int h0[256]={0},h10[256]={0};
    for(int i=0;i<65536;i++) pool[i]=(uint16_t)i;
    for(int i=0;i<m;i++){
        int r=i+(int)(xr()%(65536u-i)); uint16_t z=pool[i]; pool[i]=pool[r]; pool[r]=z;
        v0[i]=(uint8_t)(pool[i]>>8); v10[i]=(uint8_t)pool[i];
        h0[v0[i]]++; h10[v10[i]]++;
    }
    shuffle(p5); shuffle(p15);
    uint64_t twice=0;
    for(int i=0;i<m;i++){ nboth[i]=m-h0[v0[i]]-h10[v10[i]]+1; twice+=nboth[i]; }
    return twice/2;
}

typedef struct { uint64_t a,b,c,d,ba,bb,cc; } Counts;
static inline void observe(Counts *r,const uint32_t *D,int m,int s,int len,
                           int i,int j){
    const int a=i/len,b=j/len, x=i%len,y=j%len;
    const int both=(v0[a]!=v0[b] && v10[a]!=v10[b]);
    const uint32_t *u=D+a*len, *v=D+b*len;
    if(x==y && both){                  /* cp_nz012f: a */
        r->ba++;
        int row=x/s, col=x%s;
        for(int w=0;w<len;w++)
            if(w/s!=row && w%s!=col && u[w]==v[w]) r->a++;
    } else if(x/s!=y/s && x%s!=y%s){
        if(a==b){                      /* cp_nz012f: b and c */
            r->bb++; r->cc+=nboth[a];
            int p=(x/s)*s+y%s,q=(y/s)*s+x%s;
            for(int k=0;k<m;k++) if(k!=a){
                const uint32_t *z=D+k*len;
                if(z[p]==z[q]) r->b++;
                if(v0[k]!=v0[a] && v10[k]!=v10[a] && z[x]==z[y]) r->c++;
            }
        } else if(both && u[y]==v[x]) r->d++;    /* cp_nz2: same four-cell test */
    }
}

/* Group records on the high bits of a 32-bit word. Within one group
 * use linked lists and require exact equality, including all tied pairs. */
enum { PARTS=8192, HEADS=65536, SHIFT=19 };
typedef struct { uint32_t word, index; } Record;
static uint32_t count[PARTS], pos[PARTS], head[HEADS];
static Record staging[PARTS][8] __attribute__((aligned(64)));
static int trial(const Group *g,int t,uint32_t *D, Record *items){
    const int m=g->m,s=g->side,len=s*s,n=m*len;
    uint8_t key[16],bp[16],ct[16],ref[16];
    uint64_t combos=sample(t,m,key,bp);
    __m128i round_keys[11]; rmd_aes128_generate_round_keys(key,round_keys);
    uint32_t rk[44]; aes128_key_expansion(key,rk);
    Counts r={0};
    for(int diag=0;diag<4;diag++){
        memset(count,0,sizeof(count));
        int at=0;
        for(int i=0;i<m;i++){
            bp[0]=v0[i]; bp[10]=v10[i];
            for(int j=0;j<s;j++){
                bp[5]=p5[j];
                for(int k=0;k<s;k++){
                    bp[15]=p15[k];
                    rmd_aes128_encrypt(bp,ct,round_keys,5);
                    if(at==0){
                        aes_enc_rounds(ref,bp,rk,5);
                        if(memcmp(ref,ct,16)) return 2;
                    }
                    uint32_t v=rmd_aes_inv_diag_val(ct,diag);
                    count[v>>SHIFT]++;
                    D[at++]=v;
                }
            }
        }
        uint32_t end=0,cap=0;
        for(int h=0;h<PARTS;h++){
            pos[h]=end;
            if(count[h]>cap) cap=count[h];
            end+=(count[h]+7u)&~7u;
        }
        if(at!=n || end>(uint32_t)n+7*PARTS) return 3;
        for(int i=0;i<n;i++){
            uint32_t v=D[i],h=v>>SHIFT,p=pos[h]++;
            staging[h][p&7]=(Record){v,(uint32_t)i};
            if((p&7)==7){
                Record *dst=items+p-7;
                for(int j=0;j<8;j+=2)
                    _mm_stream_si128((__m128i*)(dst+j),_mm_load_si128((const __m128i*)(staging[h]+j)));
            }
        }
        _mm_sfence();
        uint32_t *next=malloc((size_t)cap*sizeof(*next));
        if(!next) return 4;
        for(int h=0;h<PARTS;h++){
            uint32_t rem=pos[h]&7;
            if(rem) memcpy(items+pos[h]-rem,staging[h],rem*sizeof(Record));
            const Record *z=items+pos[h]-count[h];
            memset(head,0xff,sizeof(head));
            for(uint32_t j=0;j<count[h];j++){
                uint32_t w=z[j].word, low=w&(HEADS-1);
                for(uint32_t k=head[low]; k!=UINT32_MAX; k=next[k])
                    if(z[k].word==w) observe(&r,D,m,s,len,(int)z[k].index,(int)z[j].index);
                next[j]=head[low]; head[low]=j;
            }
        }
        free(next);
    }
    if((r.a|r.b|r.c|r.d)&1) return 5;
    printf("T %d",t);
    const uint64_t values[]={r.a/2,r.b/2,r.c/2,r.a,r.b,r.c,r.ba,r.bb,combos,r.cc,r.d/2,r.d};
    for(size_t k=0;k<sizeof(values)/sizeof(values[0]);k++) printf(" %" PRIu64,values[k]);
    puts(""); fflush(stdout);
    return 0;
}
int main(int argc,char **argv){
    if(argc!=4){ fprintf(stderr,"usage: %s GROUP FIRST TRIALS\n",argv[0]);return 1; }
    const Group *g=NULL;
    for(size_t i=0;i<sizeof(groups)/sizeof(groups[0]);i++)
        if(!strcmp(groups[i].name,argv[1]))g=&groups[i];
    int t0=atoi(argv[2]),nt=atoi(argv[3]);
    if(!g||t0<0||nt<1||t0>=g->trials||nt>g->trials-t0||!aes_self_test()) return 1;
    size_t n=(size_t)g->m*g->side*g->side;
    uint32_t *D=malloc(n*sizeof(*D));
    size_t bytes=(n+PARTS*7)*sizeof(Record);
    Record *items=aligned_alloc(64,(bytes+63)&~(size_t)63);
    if(!D||!items){ fprintf(stderr,"allocation failure\n"); return 1; }
    printf("# cp_table9_four %s s0=%d s1=%d s2=%d rounds=5 seed=42 t_start=%d trials=%d\n",
           g->name,g->m,g->side,g->side,t0,nt);fflush(stdout);
    for(int t=t0;t<t0+nt;t++){
        int err=trial(g,t,D,items);
        if(err){fprintf(stderr,"error %d in %s trial %d\n",err,g->name,t);return err;}
    }
    free(D); free(items);
    return 0;
}
