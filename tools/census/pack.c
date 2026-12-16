/* Produce one lexicographically minimal, unoriented spiral per graph.
   Uses the same cyclic orders as the independent symmetry audit. */
#undef NDEBUG
#define main verify_program
#include "verify.c"
#undef main

static byte turn[MAX][MAX];
static int check(int n,byte *best){
    /* Exact inverse test against original labeled graph. */
    int rim[MAX],left[MAX],lo=0,hi=2;
    for(int i=0;i<n;i++)left[i]=d[i]-2;
    for(int i=0;i<3;i++)rim[i]=best[i];
    for(int i=3;i<n-1;i++){
        int v=best[i];
        if(turn[rim[hi]][rim[lo]]!=v)return 0;
        left[rim[lo]]--;left[rim[hi]]--;
        while(hi-lo>=2&&!left[rim[lo]]){
            if(turn[rim[lo]][rim[lo+1]]!=v)return 0;
            left[v]--;left[rim[++lo]]--;
        }
        while(hi-lo>=2&&!left[rim[hi]]){
            if(turn[rim[hi-1]][rim[hi]]!=v)return 0;
            left[v]--;left[rim[--hi]]--;
        }
        if(hi-lo<1||left[v]<=0||left[rim[lo]]<=0||left[rim[hi]]<=0)return 0;
        rim[++hi]=v;
    }
    if(hi-lo+1!=d[best[n-1]])return 0;
    for(int i=lo;i<=hi;i++)
        if(left[rim[i]]!=1||turn[rim[i]][rim[i==hi?lo:i+1]]!=best[n-1])return 0;
    return 1;
}

static void spiral(int n,byte *best){
    int seen[MAX]={0},stamp=0;
    byte rim[MAX],path[MAX],code[12];
    memset(best,255,12);
    for(int degree=5;degree<=6;degree++){
        for(int sign=-1;sign<=1;sign+=2){
            for(int i=0;i<n;i++)for(int j=0;j<d[i];j++)
                turn[i][adj[i][j]]=adj[i][(j+sign+d[i])%d[i]];
            for(int u=0;u<n;u++)if(d[u]==degree)
            for(int j=0;j<degree;j++){
                int v=adj[u][j],w=turn[v][u];
                ++stamp;
                seen[u]=seen[v]=seen[w]=stamp;
                path[0]=rim[0]=u;path[1]=rim[1]=v;path[2]=rim[2]=w;
                int lo=0,hi=2,k=0,smaller=0;
                for(int l=0;l<n;l++){
                    if(l>=3){
                        int x=turn[rim[hi]][rim[lo]];
                        if(seen[x]==stamp)break;
                        seen[x]=stamp;
                        path[l]=x;
                        while(hi-lo>=2&&turn[rim[lo]][rim[lo+1]]==x)lo++;
                        while(hi-lo>=2&&turn[rim[hi-1]][rim[hi]]==x)hi--;
                        rim[++hi]=x;
                    }
                    if(!smaller){
                        if(l+1==best[k] && d[path[l]]==6)break;
                        if(l+1<best[k] && d[path[l]]==5)smaller=1;
                    }
                    if(d[path[l]]==5)code[k++]=l+1;
                    if(!smaller&&k==12)break;
                    if(l==n-1){
                        assert(k==12&&memcmp(code,best,12)<0);
                        if(check(n,path))memcpy(best,code,12);
                    }
                }
            }
        }
        if(best[0]!=255)return;
    }
}
int main(int argc,char **argv){
    if(argc!=3)return 2;
    FILE *f=fopen(argv[1],"rb");if(!f)return 3;
    FILE *out=fopen(argv[2],"wb");if(!out)return 4;
    long long off=0;
    int n;
    while((n=getc(f))!=EOF){
        assert(n>=12 && n<MAX);
        int order=getc(f),op=getc(f);
        assert(order>=1 && order<=120);
        for(int i=0;i<n;i++){
            int j=0,x;
            while((x=getc(f))!=255){
                assert(x>=0 && x<n && j<6);
                adj[i][j]=x;pos[i][x]=j++;
            }
            assert(j>=5);d[i]=j;
        }
        Signature s=classify(n,order,op);
        byte buf[18]={n,order,s.proper,s.period,s.inv,s.mir};
        spiral(n,buf+6);
        if(buf[6]==255){
            fprintf(stderr,"No spiral at %s %lld (V=%d O=%d)\n",argv[1],off,n,order);return 5;
        }
        assert(fwrite(buf,1,18,out)==18);
        off+=7*n-9;
    }
    assert(!ferror(f));fclose(f);
    if(fclose(out))return 6;
    return 0;
}
