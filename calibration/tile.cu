// A 32xK times (8xK)^T signed byte tile. K is a positive multiple of 512.
// Each warp evaluates 512 channels for all 256 output entries in parallel.
extern "C" __global__ void tile_partials(const int *__restrict__ x,
    const int *__restrict__ y, int *partials, int k) {
    const int chunk = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    if (chunk >= k/512) return;
    const int g=(threadIdx.x & 31)/4, t=threadIdx.x & 3;
    const int stride=k/4;
    int p[8]={0};
    #pragma unroll 4
    for(int s=0;s<128;s+=8) {
        const int at=g*stride+chunk*128+s+t;
        int b0=y[at], b1=y[at+4];
        #pragma unroll
        for(int h=0;h<2;h++) {
            const int a=at+16*h*stride;
            asm volatile(
              "mma.sync.aligned.m16n8k32.row.col.s32.s8.s8.s32 "
              "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
              : "+r"(p[4*h]),"+r"(p[4*h+1]),"+r"(p[4*h+2]),"+r"(p[4*h+3])
              : "r"(x[a]),"r"(x[a+8*stride]),"r"(x[a+4]),"r"(x[a+8*stride+4]),
                "r"(b0),"r"(b1));
        }
    }
    #pragma unroll
    for(int j=0;j<4;j++) {
        const int idx=chunk*256 + (g+j*8)*8 + 2*t;
        partials[idx]=p[2*j];
        partials[idx+1]=p[2*j+1];
    }
}

// One block reduces a row. Return the low byte in integer half-units.
extern "C" __global__ void tile_reduce(const int *partials,int *out,int k) {
    __shared__ int sums[256];
    int tid=threadIdx.x, lane=tid%8, start=tid/8;
    int cell=blockIdx.x*8+lane;
    int v=0;
    for(int c=start;c<k/512;c+=32) v+=partials[c*256+cell];
    sums[tid]=v;
    __syncthreads();
    for(int step=128;step>=8;step/=2) {
        if(tid<step) sums[tid]+=sums[tid+step];
        __syncthreads();
    }
    if(tid<8) out[cell]=sums[tid]&255;
}
