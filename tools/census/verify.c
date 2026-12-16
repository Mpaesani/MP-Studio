/* Independently recover the automorphisms of a spherical triangulation.
 * They are forced by the image of a dart and the choice of orientation.
 * Output: dual size, order, number of proper rotations, maximum proper
 * order, inversion, number of mirrors, m2 m4 m6 m12, count, byte offset.
 */
#undef NDEBUG
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
enum { MAX=152 };
typedef unsigned char byte;
typedef struct {int nv,order,proper,period,inv,mir,m2,m4,m6,m12;} Signature;
typedef struct {Signature sig; long long count,offset;} Record;
static int d[MAX],adj[MAX][6],pos[MAX][MAX],p[MAX],todo[MAX],par[MAX],pent[12];
static int vs[MAX],es[MAX][6],fs[MAX][6],adj5[MAX];
static Record records[10000];
static int nrec;

static int extend(int n, int u, int x, int port, int sign) {
    int a=adj[u][0],b=adj[x][port];
    if(adj5[u]!=adj5[x] || d[a]!=d[b])return 0;
    memset(p,-1,n*sizeof(int));
    todo[0]=u; todo[1]=a;
    par[u]=a; par[a]=u;
    p[u]=x; p[a]=b;
    int tail=2;
    for(int h=0;h<tail;++h){
        int i=todo[h], j=p[i], z=par[i];
        int l=pos[i][z],r=pos[j][p[z]];
        for(int k=1;k<d[i];++k) {
            if(++l==d[i])l=0;
            r+=sign;
            if(r==d[j])r=0;
            if(r<0)r=d[j]-1;
            int s=adj[i][l], t=adj[j][r];
            if(p[s]<0) {
                if(d[s]!=d[t])return 0;
                p[s]=t; par[s]=i; todo[tail++]=s;
            }else if(p[s]!=t)return 0;
        }
    }
    assert(tail==n);
    return 1;
}
static int period(int n){
    byte visited[MAX]={0};
    int m=1;
    for(int i=0;i<n;++i)if(!visited[i]){
        int j=i,t=0;
        do {assert(!visited[j]);visited[j]=1;j=p[j];++t;}while(j!=i);
        if(t>m)m=t;
    }
    return m;
}
static void addsite(int counts[],int k){
    assert(k>=1 && k<=12);
    counts[k]++;
}
static Signature classify(int n,int order,int op) {
    Signature s={n,order,0,1,0,0,0,0,0,0};
    int k=0,ops=0;
    memset(vs,0,n*sizeof(int));
    memset(es,0,n*sizeof(es[0]));
    memset(fs,0,n*sizeof(fs[0]));
    for(int i=0;i<n;i++)if(d[i]==5){
        assert(k<12); pent[k++]=i;
        adj5[i]=0;
        for(int m=0;m<5;m++)adj5[i]+=d[adj[i][m]]==5;
    }
    assert(k==12);
    for(int l=0;l<12;l++)for(int port=0;port<5;port++)for(int sign=-1;sign<=1;sign+=2){
        if(!extend(n,pent[0],pent[l],port,sign))continue;
        ops++;
        int r=period(n),fixed=0;
        if(sign==1){s.proper++;if(s.period<r)s.period=r;}
        for(int i=0;i<n;i++){
            int u=p[i];
            if(i==u){fixed=1;vs[i]++;}
            for(int j=0;j<d[i];j++){
                int a=adj[i][j],b=adj[i][j+1==d[i]?0:j+1];
                if(i>a)continue;
                int v=p[a],w=p[b];
                if((u==i&&v==a)||(u==a&&v==i)){fixed=1;es[i][j]++;}
                if(i<b && (u==i||u==a||u==b) && (v==i||v==a||v==b) && (w==i||w==a||w==b))
                    fs[i][j]++;
            }
        }
        if(sign==-1 && r==2){if(fixed)s.mir++;else s.inv++;}
    }
    if(ops!=order || (op && op!=s.proper) || s.inv>1){
        fprintf(stderr,"Order error n=%d got %d,%d expected %d,%d\n",n,ops,s.proper,order,op); exit(2);
    }
    int counts[13]={0};
    for(int i=0;i<n;i++){
        addsite(counts,vs[i]);
        for(int j=0;j<d[i];j++){
            if(i>adj[i][j])continue;
            addsite(counts,es[i][j]);
            if(i<adj[i][(j+1)%d[i]])addsite(counts,fs[i][j]);
        }
    }
    for(int i=1;i<=12;i++)assert(counts[i]*i%order==0);
    s.m2=counts[2]*2/order;s.m4=counts[4]*4/order;
    s.m6=counts[6]*6/order;s.m12=counts[12]*12/order;
    return s;
}
int main(int argc,char **argv){
    if(argc!=2)return 2;
    FILE *f=fopen(argv[1],"rb");if(!f)return 3;
    long long off=0;
    int n;
    while((n=getc(f))!=EOF){
        assert(n>=12 && n<MAX);
        int order=getc(f),op=getc(f);
        assert(order>1 && order<=120);
        for(int i=0;i<n;i++){
            int j=0,x;
            while((x=getc(f))!=255){
                assert(x>=0 && x<n && j<6);
                adj[i][j]=x;pos[i][x]=j++;
            }
            assert(j>=5);d[i]=j;
        }
        Signature s=classify(n,order,op);
        int i=nrec-1;
        while(i>=0 && memcmp(&s,&records[i].sig,sizeof s))i--;
        if(i<0){assert(nrec<10000);i=nrec++;records[i].sig=s;records[i].offset=off;}
        records[i].count++;
        off+=7*n-9;
    }
    assert(!ferror(f));fclose(f);
    for(int i=0;i<nrec;i++){
        Signature s=records[i].sig;
        printf("%d %d %d %d %d %d %d %d %d %d %lld %lld\n",s.nv,s.order,s.proper,s.period,s.inv,s.mir,s.m2,s.m4,s.m6,s.m12,records[i].count,records[i].offset);
    }
    return 0;
}
