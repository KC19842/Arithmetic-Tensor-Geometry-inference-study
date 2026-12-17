// Four kernels generated from one source. One thread evaluates one query.
using u64 = unsigned long long;
constexpr int H=1<<20;
constexpr u64 halfN=1ULL<<39;
constexpr u64 r=1ULL<<19;
__device__ __forceinline__ u64 slot(int i,int j){
    return u64(j>>1)*(H/2) + ((i>>1) & (H/2-1));
}
template<bool fold>
__device__ __forceinline__ u64 key(int i,int j){
    const u64 t=slot(i,j);
    return t+(((i>=H) && (!fold || t<halfN-r)) ? halfN : 0ULL);
}
template<bool fold,bool banks>
__device__ __forceinline__ void query(const long long *digits, int *out, int count){
    int row=blockIdx.x*blockDim.x+threadIdx.x;
    if (row>=count) return;
    int f[4]={};
    #pragma unroll
    for(int k=0;k<4;k++){
        #pragma unroll
        for(int p=0;p<7;p++)
            f[k]=10*f[k]+(int)digits[(row*4+k)*7+p];
        f[k] &= (2*H-1);
        out[5*row+k]=f[k];
    }
    const int i=f[0],j=f[1],k=f[2],l=f[3];
    if (banks){
        const int a=i&1,b=j&1,c=k&1,e=l&1;
        const int A=(b-a)*(e-c)*(key<fold>(i,j)==key<fold>(k,l));
        const int B=(a==e)*(b==c)*(key<fold>(i,l)==key<fold>(k,j));
        const int raw=-127*(A+B);
        out[5*row+4]=((raw+64)&127)-64;
    }else{
        // At this budget r=H/2, the folded slots are exactly the last J.
        const bool alias=fold && (i^k)==H && j>=2*H-2;
        out[5*row+4]=(j==l)&&((i==k)||alias);
    }
}
#define HEAD(name,fold,banks) extern "C" __global__ void name(const long long *d,int *o,int count){query<fold,banks>(d,o,count);}
HEAD(direct,false,false)
HEAD(banks,false,true)
HEAD(fold_direct,true,false)
HEAD(fold_banks,true,true)
