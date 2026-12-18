// Extra full and compact kernels for the synthetic 30-bit stress test.
SCORE_KERNEL(full10,10,false,false)
SCORE_KERNEL(packed10,10,false,true)

template<int SIDE>
__device__ __forceinline__ unsigned symmetric_product(const unsigned char* t,unsigned x,unsigned y) {
    constexpr unsigned d=1u<<DEPTH;
    constexpr unsigned stride=d*(d+SIDE)/2;
    unsigned z=1;
    #pragma unroll
    for(unsigned f=0;f<3;++f){
        unsigned a=(x>>(DEPTH*f))&(d-1), b=(y>>(DEPTH*f))&(d-1);
        unsigned u=max(a,b), v=min(a,b);
        unsigned row=u/SIDE,col=v/SIDE;
        unsigned index=f*stride+(row*(row+1)/2+col)*SIDE*SIDE+(u%SIDE)*SIDE+v%SIDE;
        z*=(t[index>>1]>>(4*(index&1)))&15;
    }
    return z;
}
template<int SIDE>
__device__ __forceinline__ void symmetric_score(const Query* x,const unsigned char* t,int* y,unsigned n,unsigned mask) {
    unsigned k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=n) return;
    Query q=x[k];
    unsigned same=symmetric_product<SIDE>(t,q.i,q.k)*symmetric_product<SIDE>(t,q.j,q.l);
    unsigned swap=symmetric_product<SIDE>(t,q.i,q.l)*symmetric_product<SIDE>(t,q.j,q.k);
    y[k]=(2u*same-swap)&mask;
}
extern "C" __global__ void triangular(const Query* x,const unsigned char* t,int* y,unsigned n,unsigned mask) {
    symmetric_score<1>(x,t,y,n,mask);
}
extern "C" __global__ void blocked(const Query* x,const unsigned char* t,int* y,unsigned n,unsigned mask) {
    symmetric_score<16>(x,t,y,n,mask);
}
