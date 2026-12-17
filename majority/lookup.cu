// One warp per query for materialized factors. One thread for each scalar formula.
using word=unsigned;
struct Fields {int i,j,k,l;};

template<bool packed>
__device__ __forceinline__ void run(const Fields *input,int *out,int count,int n,int q,int stride,
                                    const word *a,const word *b,const word *c,const word *e){
    const int tid=blockIdx.x*blockDim.x+threadIdx.x;
    const int row=tid>>5, lane=tid&31;
    if (row>=count)return;
    const Fields p=input[row];
    a+=((p.i<<n)+p.j)*stride;
    b+=((p.k<<n)+p.l)*stride;
    c+=((p.i<<n)+p.l)*stride;
    e+=((p.k<<n)+p.j)*stride;
    int total=0;
    for (int x=lane;x<stride;x+=32){
        if(packed){
            total+=__popc((a[x]&b[x])^(c[x]&e[x]));
        }else{
            int left=(int)a[x],right=(int)b[x],left2=(int)c[x],right2=(int)e[x];
            asm("dp4a.s32.s32 %0,%1,%2,%0;" : "+r"(total) : "r"(left),"r"(right));
            asm("dp4a.s32.s32 %0,%1,%2,%0;" : "+r"(total) : "r"(left2),"r"(right2));
        }
    }
    #pragma unroll
    for(int r=16;r>0;r>>=1)total+=__shfl_down_sync(0xffffffff,total,r);
    if(lane==0)out[row]=total&((1<<q)-1);
}
#define FACTOR(name,mode) extern "C" __global__ void name(const Fields *p,int *x,int m,int n,int q,int d,const word *a,const word *b,const word *c,const word *e){run<mode>(p,x,m,n,q,d,a,b,c,e);}
FACTOR(dots,false)
FACTOR(bits,true)
extern "C" __global__ void direct(const Fields *input,int *out,int count,int n,int q){
    int r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r<count){
        Fields p=input[r];
        out[r]=(p.i==p.k)&(p.j==p.l);
    }
}
extern "C" __global__ void blocked_sparse(const Fields *input,int *out,int count,int n,int q){
    int r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r<count){
        Fields p=input[r];
        int gate=(p.i>>1)==(p.k>>1) && (p.j>>1)==(p.l>>1);
        int a=p.i&1,b=p.j&1,c=p.k&1,e=p.l&1;
        out[r]=(gate*((b-a)*(e-c)+(a==e)*(b==c)))&((1<<q)-1);
    }
}
__device__ __forceinline__ int choose(int n,int k){
    int x=1;
    for(int i=1;i<=k;i++)x=x*(n-i+1)/i;
    return x;
}
__device__ __forceinline__ int tail(int t,int forced,int mixed){
    int cut=t-forced;
    if(mixed==0)return cut<=0;
    if(cut<=0||cut>mixed)return 0;
    int val=choose(mixed-1,cut-1);
    return cut&1 ? -val : val;
}
extern "C" __global__ void majority_formula(const Fields *input,int *out,int count,int n,int q){
    int r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r>=count)return;
    Fields p=input[r];
    int mask=(1<<n)-1;
    int A=(p.i^p.j)&(p.k^p.l),B=mask^((p.i^p.l)|(p.j^p.k));
    int c=__popc(A&B),t=(n+1)>>1;
    int u=tail(t,__popc(A&~B),c);
    int v=tail(t,__popc(B&~A),c);
    if(c&1)v=-v;
    out[r]=(A|B)==mask ? (u+v)&((1<<q)-1) : 0;
}
