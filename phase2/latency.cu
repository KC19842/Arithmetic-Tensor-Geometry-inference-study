// A single dependent random cycle. Retain the final index to check actual progress.
extern "C" __global__ void chase(const unsigned* next, unsigned* out, unsigned steps) {
    unsigned idx=0;
    #pragma unroll 1
    for (unsigned t=0;t<steps;++t) idx=next[idx];
    out[0]=idx;
}
