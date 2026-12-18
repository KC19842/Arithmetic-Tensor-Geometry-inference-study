// Appended to the unmodified V5 source by phase2/device.py.
// Compile only the requested depth. All launches have complete blocks.
constexpr int H6 = DEPTH;
template<int ROWS>
__device__ __forceinline__ unsigned factor6(const unsigned char* t, const unsigned char* sm,
                                            unsigned a, unsigned b) {
    unsigned v = 1;
    constexpr int d = 1 << H6;
    #pragma unroll
    for (int r=0; r<3; ++r) {
        unsigned row = (a >> (H6*r)) & (d-1);
        unsigned col = (b >> (H6*r)) & (d-1);
        unsigned off = (row*d+col) >> 1;
        unsigned byte = int(row) < ROWS ? sm[r*(ROWS*d/2)+off] : t[r*(d*d/2)+off];
        v *= (byte >> (4*(col&1))) & 15;
    }
    return v;
}
template<int ROWS>
__device__ __forceinline__ unsigned eval6(Query x, const unsigned char* t, const unsigned char* sm) {
    return (2u*factor6<ROWS>(t,sm,x.i,x.k)*factor6<ROWS>(t,sm,x.j,x.l)
             - factor6<ROWS>(t,sm,x.i,x.l)*factor6<ROWS>(t,sm,x.j,x.k)) & ((1u<<26)-1);
}
template<bool ADJ, bool MEMO>
__device__ __forceinline__ void pair6(const Query* x,const unsigned char* t,int* y) {
    int a = blockIdx.x*256 + threadIdx.x*(ADJ?2:1);
    int b = a+(ADJ?1:128);
    Query u=x[a], v=x[b];
    unsigned value=eval6<0>(u,t,nullptr);
    bool equal = (u.i==v.i) & (u.j==v.j) & (u.k==v.k) & (u.l==v.l);
    y[a]=value;
    y[b]=(MEMO && equal) ? value : eval6<0>(v,t,nullptr);
}
template<int ROWS>
__device__ __forceinline__ void tile6(const Query* x,const unsigned char* t,int* y) {
    constexpr unsigned chunk=ROWS*(1<<H6)/2;
    extern __shared__ unsigned words[];
    const unsigned* input=reinterpret_cast<const unsigned*>(t);
    for(unsigned k=threadIdx.x;k<3*chunk/4;k+=256)
        words[k]=input[(k/(chunk/4))*(1<<(2*H6-3)) + k%(chunk/4)];
    __syncthreads();
    #pragma unroll 1
    for(int n=0;n<4;++n) {
        unsigned a=blockIdx.x*1024+threadIdx.x+256*n;
        y[a]=eval6<ROWS>(x[a],t,reinterpret_cast<const unsigned char*>(words));
    }
}
#define ENTRY(N) extern "C" __global__ void N(const Query* x,const unsigned char* t,int* y,unsigned count,unsigned mask)
ENTRY(two_near)  { pair6<true,false>(x,t,y); }
ENTRY(two_far)   { pair6<false,false>(x,t,y); }
ENTRY(memo_near) { pair6<true,true>(x,t,y); }
ENTRY(memo_far)  { pair6<false,true>(x,t,y); }
ENTRY(tile8)     { tile6<8>(x,t,y); }
ENTRY(tile32)    { tile6<32>(x,t,y); }
ENTRY(tile64)    { tile6<64>(x,t,y); }
