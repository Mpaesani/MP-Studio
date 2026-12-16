/* Local count-only Buckygen 1.1 plugin, run with -u. No pruning. */
#define FILTER record_cage
#define SUMMARY finish_census
static unsigned long long histogram[MAXN+1][121];
static FILE *sym_file;
static void open_file(void) {
    char name[80];
    sprintf(name,"nontrivial-%d-%d-%d.bin",maxnv,res,mod);
    sym_file=fopen(name,"wb");
    if (!sym_file) {perror(name); exit(2);}
}
static int record_cage(int order, int op, int flip) {
    if (flip || order < 1 || order > 120 || nv>250) abort();
    ++histogram[nv][order];
    if (order==1) return 1;
    if (!sym_file) open_file();
    unsigned char buf[7*MAXN+3];
    int i,k=0; buf[k++]=nv; buf[k++]=order; buf[k++]=op;
    for(i=0;i<nv;i++) {
        EDGE *start=firstedge[i], *e=start;
        do {buf[k++]=e->end; e=e->next;} while(e!=start);
        buf[k++]=255;
    }
    if(k!=7*nv-9 || fwrite(buf,1,k,sym_file)!=k) abort();
    return 1;
}
static void finish_census(void) {
    if (!sym_file) open_file();
    if (fclose(sym_file)) abort();
    for (int n=12;n<=maxnv;n++) {
        for(int order=1;order<=120;order++)
            if(histogram[n][order])printf("%d %d %llu\n",2*n-4,order,histogram[n][order]);
    }
}
