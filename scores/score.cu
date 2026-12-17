// P(u,v) is a product of three field-specific table entries. Each entry
// lies in [1,15]. The signed score lies in [-15^6,2*15^6], within int26.
struct Query { int i, j, k, l; };

template<int H, bool PACKED>
__device__ __forceinline__ unsigned product(const unsigned char *table,
                                            unsigned u, unsigned v) {
    constexpr unsigned mask = (1u << H) - 1;
    unsigned value = 1;
    #pragma unroll
    for (int f = 0; f < 3; ++f) {
        const unsigned row = (u >> (H * f)) & mask;
        const unsigned col = (v >> (H * f)) & mask;
        const unsigned idx = (f << (2 * H)) + (row << H) + col;
        if (PACKED) value *= (table[idx >> 1] >> (4 * (idx & 1u))) & 15u;
        else value *= table[idx];
    }
    return value;
}

template<int H, bool PARITY, bool PACKED>
__device__ __forceinline__ void score_queries(const Query *queries,
                                             const unsigned char *table,
                                             int *out, unsigned count,
                                             unsigned mask) {
    const unsigned row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= count) return;
    const Query p = queries[row];
    unsigned z = 0u - product<H,PACKED>(table, p.i, p.l) * product<H,PACKED>(table, p.j, p.k);
    if (!PARITY) {
        z += 2u * product<H,PACKED>(table, p.i, p.k) * product<H,PACKED>(table, p.j, p.l);
    }
    out[row] = static_cast<int>(z & mask);
}

#define SCORE_KERNEL(NAME,H,PARITY,PACKED) \
extern "C" __global__ void NAME(const Query *x, const unsigned char *t, int *y, \
                                unsigned count, unsigned mask) { \
    score_queries<H,PARITY,PACKED>(x,t,y,count,mask); \
}
SCORE_KERNEL(full7,7,false,false)
SCORE_KERNEL(full8,8,false,false)
SCORE_KERNEL(full9,9,false,false)
SCORE_KERNEL(parity7,7,true,false)
SCORE_KERNEL(parity8,8,true,false)
SCORE_KERNEL(parity9,9,true,false)
SCORE_KERNEL(packed7,7,false,true)
SCORE_KERNEL(packed8,8,false,true)
SCORE_KERNEL(packed9,9,false,true)
